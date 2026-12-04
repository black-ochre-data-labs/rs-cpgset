//! In-memory cohort CpG index.

use std::cmp::Ordering;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::time::{Duration, Instant};

use memchr::memchr;

use crate::chrom::ChromInterner;
use crate::error::{Error, Result};
use crate::io::{open_input, Input};
use crate::parse::{
    parse_line_fields, parse_tally_fields, trim_line, METHYLFIX_HEADER, MAX_LINE, SCAN_BUF,
    TALLY_HEADER,
};
use crate::stats::{Classification, CohortStats, Genotype};

/// Flush pending novel sites into the sorted columns once this many accumulate.
const PENDING_MERGE_THRESHOLD: usize = 16_384;

/// Site key: interned chromosome id plus start (end is always start + 2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SiteKey {
    pub chrom_id: u32,
    pub start: i32,
}

/// API / test key using chromosome name bytes and BED coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CpgKey {
    pub chrom: Vec<u8>,
    pub start: i32,
    pub end: i32,
}

/// Progress while processing one input file.
#[derive(Debug, Clone)]
pub struct FileProgress {
    /// 1-based index in the batch.
    pub index: usize,
    /// Number of files in the batch.
    pub total: usize,
    /// Input path.
    pub path: String,
    /// `false` when starting, `true` when finished.
    pub done: bool,
    /// Set when `done` is true.
    pub elapsed: Duration,
    /// Distinct CpG keys in the index after this file.
    pub sites: usize,
    /// Sites added by this file (set when `done` is true).
    pub new_sites: usize,
}

/// Last chromosome name seen during ingest (avoids hash on consecutive repeats).
struct LastChrom {
    name: Vec<u8>,
    id: u32,
    valid: bool,
}

impl LastChrom {
    fn new() -> Self {
        Self {
            name: Vec::with_capacity(16),
            id: 0,
            valid: false,
        }
    }

    #[inline]
    fn get_or_intern(&mut self, chrom: &mut ChromInterner, name: &[u8]) -> u32 {
        if self.valid && self.name == name {
            return self.id;
        }
        let id = chrom.id(name);
        self.name.clear();
        self.name.extend_from_slice(name);
        self.id = id;
        self.valid = true;
        id
    }
}

/// Sorted start/stats columns for one interned chromosome, plus a pending buffer
/// for novel sites that would otherwise require mid-vector inserts.
pub(crate) struct ChromColumn {
    pub(crate) starts: Vec<i32>,
    pub(crate) stats: Vec<CohortStats>,
    /// Index of the last accessed sorted site (forward-cursor ingest).
    cursor: usize,
    pending: Vec<(i32, CohortStats)>,
}

impl ChromColumn {
    fn new() -> Self {
        Self {
            starts: Vec::new(),
            stats: Vec::new(),
            cursor: 0,
            pending: Vec::new(),
        }
    }

    fn get(&self, start: i32) -> Option<&CohortStats> {
        if let Ok(i) = self.starts.binary_search(&start) {
            return Some(&self.stats[i]);
        }
        self.pending
            .iter()
            .find(|(s, _)| *s == start)
            .map(|(_, st)| st)
    }

    /// Apply `f` to the stats for `start`, creating the site if needed.
    /// Returns `true` when a new distinct site was created.
    fn upsert<F>(&mut self, start: i32, mut f: F) -> bool
    where
        F: FnMut(&mut CohortStats),
    {
        if self.starts.is_empty() {
            let mut s = CohortStats::default();
            f(&mut s);
            self.starts.push(start);
            self.stats.push(s);
            self.cursor = 0;
            return true;
        }

        let cur = self.starts[self.cursor];
        if start == cur {
            f(&mut self.stats[self.cursor]);
            return false;
        }

        if start > cur {
            let len = self.starts.len();
            while self.cursor + 1 < len && self.starts[self.cursor + 1] <= start {
                self.cursor += 1;
            }
            if self.starts[self.cursor] == start {
                f(&mut self.stats[self.cursor]);
                return false;
            }
            // Append when past the current end (coordinate-sorted happy path).
            if self.cursor + 1 == len && start > self.starts[self.cursor] {
                let mut s = CohortStats::default();
                f(&mut s);
                self.starts.push(start);
                self.stats.push(s);
                self.cursor = self.starts.len() - 1;
                return true;
            }
            return self.upsert_pending(start, f);
        }

        // Inversion: binary-search the already-sorted column.
        match self.starts.binary_search(&start) {
            Ok(i) => {
                f(&mut self.stats[i]);
                self.cursor = i;
                false
            }
            Err(_) => self.upsert_pending(start, f),
        }
    }

    fn upsert_pending<F>(&mut self, start: i32, mut f: F) -> bool
    where
        F: FnMut(&mut CohortStats),
    {
        if let Some((_, s)) = self.pending.iter_mut().find(|(s, _)| *s == start) {
            f(s);
            return false;
        }
        let mut s = CohortStats::default();
        f(&mut s);
        self.pending.push((start, s));
        true
    }

    fn needs_merge(&self) -> bool {
        self.pending.len() >= PENDING_MERGE_THRESHOLD
    }

    /// Sort+aggregate pending and merge into the sorted columns, summing duplicates.
    pub(crate) fn merge_pending(&mut self) {
        if self.pending.is_empty() {
            return;
        }
        self.pending.sort_unstable_by_key(|&(s, _)| s);

        let mut agg: Vec<(i32, CohortStats)> = Vec::with_capacity(self.pending.len());
        for (start, stats) in self.pending.drain(..) {
            if let Some((last_start, last_stats)) = agg.last_mut() {
                if *last_start == start {
                    last_stats.merge_from(&stats);
                    continue;
                }
            }
            agg.push((start, stats));
        }

        if self.starts.is_empty() {
            self.starts.reserve(agg.len());
            self.stats.reserve(agg.len());
            for (start, stats) in agg {
                self.starts.push(start);
                self.stats.push(stats);
            }
            self.cursor = self.starts.len().saturating_sub(1);
            return;
        }

        let mut new_starts = Vec::with_capacity(self.starts.len() + agg.len());
        let mut new_stats = Vec::with_capacity(self.starts.len() + agg.len());
        let mut i = 0usize;
        let mut j = 0usize;
        while i < self.starts.len() && j < agg.len() {
            match self.starts[i].cmp(&agg[j].0) {
                Ordering::Less => {
                    new_starts.push(self.starts[i]);
                    new_stats.push(std::mem::take(&mut self.stats[i]));
                    i += 1;
                }
                Ordering::Greater => {
                    new_starts.push(agg[j].0);
                    new_stats.push(std::mem::take(&mut agg[j].1));
                    j += 1;
                }
                Ordering::Equal => {
                    let mut s = std::mem::take(&mut self.stats[i]);
                    s.merge_from(&agg[j].1);
                    new_starts.push(self.starts[i]);
                    new_stats.push(s);
                    i += 1;
                    j += 1;
                }
            }
        }
        while i < self.starts.len() {
            new_starts.push(self.starts[i]);
            new_stats.push(std::mem::take(&mut self.stats[i]));
            i += 1;
        }
        while j < agg.len() {
            new_starts.push(agg[j].0);
            new_stats.push(std::mem::take(&mut agg[j].1));
            j += 1;
        }
        self.starts = new_starts;
        self.stats = new_stats;
        self.cursor = self.starts.len().saturating_sub(1);
    }
}

/// Cohort-wide CpG index.
pub struct Index {
    pub(crate) chrom: ChromInterner,
    pub(crate) columns: Vec<ChromColumn>,
    pub(crate) n_sites: usize,
    /// Chromosome id of the column that may hold unmerged pending sites.
    pub(crate) active_chrom: Option<u32>,
}

impl Index {
    /// Empty index (no large site-map preallocation).
    pub fn new() -> Self {
        Self {
            chrom: ChromInterner::new(),
            columns: Vec::new(),
            n_sites: 0,
            active_chrom: None,
        }
    }

    /// Empty index (unit tests; same as [`Index::new`]).
    #[cfg(test)]
    pub(crate) fn new_small() -> Self {
        Self::new()
    }

    /// Number of distinct CpG keys in the index.
    pub fn len(&self) -> usize {
        self.n_sites
    }

    pub fn is_empty(&self) -> bool {
        self.n_sites == 0
    }

    /// Stats for a site keyed by chrom and start (end is derived).
    ///
    /// Does not intern unknown chromosome names.
    pub fn lookup(&self, key: &CpgKey) -> Option<&CohortStats> {
        let chrom_id = self.chrom.lookup(&key.chrom)?;
        self.columns.get(chrom_id as usize)?.get(key.start)
    }

    /// Convenience for tests and manual inserts.
    pub fn add_observation(
        &mut self,
        chrom: &[u8],
        start: i32,
        genotype: Genotype,
        class: Classification,
    ) -> std::result::Result<(), ()> {
        let chrom_id = self.chrom.id(chrom);
        self.ensure_column(chrom_id);
        self.prepare_chrom(chrom_id);
        let mut result = Ok(());
        let is_new = self.columns[chrom_id as usize].upsert(start, |stats| {
            result = stats.add(genotype, class);
        });
        if is_new {
            self.n_sites += 1;
        }
        self.maybe_merge_pending(chrom_id);
        result
    }

    /// Ingest one BED / methylfix path (plain or `.gz`).
    pub fn ingest_path(&mut self, path: impl AsRef<Path>) -> Result<()> {
        let path = path.as_ref();
        let source = path.display().to_string();
        match open_input(path)? {
            Input::Plain(f) => self.ingest_reader(f, &source),
            Input::Gzip(g) => self.ingest_reader(g, &source),
        }
    }

    /// Seed the index from a previously written cohort tally TSV (plain or `.gz`).
    ///
    /// Requires the exact output header. Duplicate `chrom`+`start` rows are an error.
    /// After a successful load, columns are fully merged and ready for further ingest.
    pub fn load_tsv(&mut self, path: impl AsRef<Path>) -> Result<()> {
        let path = path.as_ref();
        let source = path.display().to_string();
        match open_input(path)? {
            Input::Plain(f) => self.load_reader(f, &source),
            Input::Gzip(g) => self.load_reader(g, &source),
        }
    }

    /// Process paths in order. If `seed_largest` is true, the largest file
    /// (by byte size) is loaded first; final counts are unchanged.
    pub fn ingest_paths<F>(
        &mut self,
        paths: &[String],
        seed_largest: bool,
        mut on_progress: F,
    ) -> Result<()>
    where
        F: FnMut(FileProgress),
    {
        let mut ordered: Vec<String> = paths.to_vec();
        if seed_largest {
            ordered = seed_order_by_size(ordered);
        }
        let total = ordered.len();
        let mut prev_sites = 0usize;
        for (i, path) in ordered.iter().enumerate() {
            on_progress(FileProgress {
                index: i + 1,
                total,
                path: path.clone(),
                done: false,
                elapsed: Duration::ZERO,
                sites: 0,
                new_sites: 0,
            });
            let start = Instant::now();
            self.ingest_path(path).map_err(|e| {
                Error::message(format!("add file {path}: {e}"))
            })?;
            let sites = self.len();
            on_progress(FileProgress {
                index: i + 1,
                total,
                path: path.clone(),
                done: true,
                elapsed: start.elapsed(),
                sites,
                new_sites: sites - prev_sites,
            });
            prev_sites = sites;
        }
        Ok(())
    }

    fn ensure_column(&mut self, chrom_id: u32) {
        let need = chrom_id as usize + 1;
        if self.columns.len() < need {
            self.columns.resize_with(need, ChromColumn::new);
        }
    }

    /// Merge previous chromosome pending when the active chromosome changes.
    fn prepare_chrom(&mut self, chrom_id: u32) {
        if let Some(prev) = self.active_chrom {
            if prev != chrom_id {
                self.columns[prev as usize].merge_pending();
                self.reconcile_site_count();
                self.active_chrom = Some(chrom_id);
            }
        } else {
            self.active_chrom = Some(chrom_id);
        }
    }

    fn reconcile_site_count(&mut self) {
        self.n_sites = self
            .columns
            .iter()
            .map(|c| c.starts.len() + c.pending.len())
            .sum();
    }

    fn maybe_merge_pending(&mut self, chrom_id: u32) {
        if self.columns[chrom_id as usize].needs_merge() {
            self.columns[chrom_id as usize].merge_pending();
            self.reconcile_site_count();
        }
    }

    fn finish_ingest_file(&mut self) {
        for col in &mut self.columns {
            col.merge_pending();
        }
        self.reconcile_site_count();
        self.active_chrom = None;
    }

    fn load_reader<R: Read>(&mut self, r: R, source: &str) -> Result<()> {
        let mut reader = BufReader::with_capacity(SCAN_BUF, r);
        let mut spill = Vec::new();
        let mut line_num = 0usize;
        let mut last_chrom = LastChrom::new();
        let mut saw_header = false;

        loop {
            let available = {
                let data = reader.fill_buf().map_err(|e| {
                    Error::io_context(format!("{source}: read"), e)
                })?;
                if data.is_empty() {
                    break;
                }
                data.len()
            };

            let data = reader.fill_buf().map_err(|e| {
                Error::io_context(format!("{source}: read"), e)
            })?;
            let mut offset = 0usize;
            while let Some(rel) = memchr(b'\n', &data[offset..]) {
                let end = offset + rel;
                line_num += 1;
                if spill.is_empty() {
                    let line = trim_line(&data[offset..end]);
                    self.load_line(line, source, line_num, &mut last_chrom, &mut saw_header)?;
                } else {
                    if spill.len() + (end - offset) > MAX_LINE {
                        return Err(Error::io_context(
                            format!("{source}: read"),
                            std::io::Error::new(
                                std::io::ErrorKind::InvalidData,
                                "token too long",
                            ),
                        ));
                    }
                    spill.extend_from_slice(&data[offset..end]);
                    let line = trim_line(&spill);
                    self.load_line(line, source, line_num, &mut last_chrom, &mut saw_header)?;
                    spill.clear();
                }
                offset = end + 1;
            }

            if offset < available {
                let rest = available - offset;
                if spill.len() + rest > MAX_LINE {
                    return Err(Error::io_context(
                        format!("{source}: read"),
                        std::io::Error::new(
                            std::io::ErrorKind::InvalidData,
                            "token too long",
                        ),
                    ));
                }
                spill.extend_from_slice(&data[offset..available]);
            }
            reader.consume(available);
        }

        if !spill.is_empty() {
            line_num += 1;
            let line = trim_line(&spill);
            self.load_line(line, source, line_num, &mut last_chrom, &mut saw_header)?;
        }
        if !saw_header {
            return Err(Error::parse(
                source,
                0,
                "missing tally header",
            ));
        }
        self.finish_ingest_file();
        Ok(())
    }

    fn load_line(
        &mut self,
        line: &[u8],
        source: &str,
        line_num: usize,
        last_chrom: &mut LastChrom,
        saw_header: &mut bool,
    ) -> Result<()> {
        if line.is_empty() || line[0] == b'#' {
            return Ok(());
        }
        if !*saw_header {
            if line != TALLY_HEADER {
                return Err(Error::parse(
                    source,
                    line_num,
                    "expected tally header",
                ));
            }
            *saw_header = true;
            return Ok(());
        }
        let (chrom_name, row) = parse_tally_fields(line, source, line_num)?;
        let chrom_id = last_chrom.get_or_intern(&mut self.chrom, chrom_name);
        self.ensure_column(chrom_id);
        self.prepare_chrom(chrom_id);

        if self.columns[chrom_id as usize].get(row.start).is_some() {
            return Err(Error::parse(
                source,
                line_num,
                format!(
                    "duplicate site {} {}",
                    String::from_utf8_lossy(chrom_name),
                    row.start
                ),
            ));
        }

        let is_new = self.columns[chrom_id as usize].upsert(row.start, |stats| {
            stats.merge_from(&row.stats);
        });
        debug_assert!(is_new);
        if is_new {
            self.n_sites += 1;
        }
        self.maybe_merge_pending(chrom_id);
        Ok(())
    }

    fn ingest_reader<R: Read>(&mut self, r: R, source: &str) -> Result<()> {
        let mut reader = BufReader::with_capacity(SCAN_BUF, r);
        let mut spill = Vec::new();
        let mut line_num = 0usize;
        let mut last_chrom = LastChrom::new();

        loop {
            let available = {
                let data = reader.fill_buf().map_err(|e| {
                    Error::io_context(format!("{source}: read"), e)
                })?;
                if data.is_empty() {
                    break;
                }
                // Copy length before we parse; we must not hold the borrow across consume.
                data.len()
            };

            // Re-borrow for scanning. fill_buf is stable until consume.
            let data = reader.fill_buf().map_err(|e| {
                Error::io_context(format!("{source}: read"), e)
            })?;
            let mut offset = 0usize;
            while let Some(rel) = memchr(b'\n', &data[offset..]) {
                let end = offset + rel;
                line_num += 1;
                if spill.is_empty() {
                    let line = trim_line(&data[offset..end]);
                    self.ingest_line(line, source, line_num, &mut last_chrom)?;
                } else {
                    if spill.len() + (end - offset) > MAX_LINE {
                        return Err(Error::io_context(
                            format!("{source}: read"),
                            std::io::Error::new(
                                std::io::ErrorKind::InvalidData,
                                "token too long",
                            ),
                        ));
                    }
                    spill.extend_from_slice(&data[offset..end]);
                    let line = trim_line(&spill);
                    self.ingest_line(line, source, line_num, &mut last_chrom)?;
                    spill.clear();
                }
                offset = end + 1;
            }

            if offset < available {
                let rest = available - offset;
                if spill.len() + rest > MAX_LINE {
                    return Err(Error::io_context(
                        format!("{source}: read"),
                        std::io::Error::new(
                            std::io::ErrorKind::InvalidData,
                            "token too long",
                        ),
                    ));
                }
                spill.extend_from_slice(&data[offset..available]);
            }
            reader.consume(available);
        }

        if !spill.is_empty() {
            line_num += 1;
            let line = trim_line(&spill);
            self.ingest_line(line, source, line_num, &mut last_chrom)?;
        }
        self.finish_ingest_file();
        Ok(())
    }

    #[inline]
    fn ingest_line(
        &mut self,
        line: &[u8],
        source: &str,
        line_num: usize,
        last_chrom: &mut LastChrom,
    ) -> Result<()> {
        if line.is_empty() || line[0] == b'#' || line == METHYLFIX_HEADER {
            return Ok(());
        }
        let (chrom_name, site) = parse_line_fields(line, source, line_num)?;
        let chrom_id = last_chrom.get_or_intern(&mut self.chrom, chrom_name);
        self.ensure_column(chrom_id);
        self.prepare_chrom(chrom_id);

        let is_new = if site.count_only {
            self.columns[chrom_id as usize].upsert(site.start, |stats| {
                stats.add_count();
            })
        } else {
            self.columns[chrom_id as usize].upsert(site.start, |stats| {
                let _ = stats.add_full(
                    site.genotype,
                    site.classification,
                    site.hom_created,
                    site.de_novo,
                    site.offset_cpg,
                );
            })
        };
        if is_new {
            self.n_sites += 1;
        }
        self.maybe_merge_pending(chrom_id);
        Ok(())
    }
}

impl Default for Index {
    fn default() -> Self {
        Self::new()
    }
}

pub(crate) fn seed_order_by_size(paths: Vec<String>) -> Vec<String> {
    let mut items: Vec<(String, u64)> = paths
        .into_iter()
        .map(|path| {
            let size = std::fs::metadata(&path).map(|m| m.len()).unwrap_or(0);
            (path, size)
        })
        .collect();
    items.sort_by(|a, b| b.1.cmp(&a.1));
    items.into_iter().map(|(path, _)| path).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::{
        CLASS_AMBIGUOUS, CLASS_CONFOUNDING, CLASS_IGNORE, CLASS_NON_CONFOUNDING, GENOTYPE_HET,
        GENOTYPE_HOM,
    };
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    fn write_bed(path: &std::path::Path, content: &str) {
        std::fs::write(path, content).unwrap();
    }

    fn temp_dir() -> std::path::PathBuf {
        let mut d = std::env::temp_dir();
        d.push(format!(
            "rs-cpgset-idx-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn index_counts_methylfix() {
        let dir = temp_dir();
        write_bed(
            &dir.join("a.bed"),
            "chr1\t1\t3\ttrue\tignore\tfalse\tfalse\thom\nchr1\t10\t12\tfalse\tambiguous\ttrue\ttrue\thet\n",
        );
        write_bed(
            &dir.join("b.bed"),
            "chr1\t1\t3\tfalse\tconfounding\ttrue\tfalse\thet\nchr1\t20\t22\tfalse\tnon-confounding\tfalse\tfalse\thom\n",
        );

        let mut idx = Index::new_small();
        let paths = vec![
            dir.join("a.bed").to_string_lossy().into_owned(),
            dir.join("b.bed").to_string_lossy().into_owned(),
        ];
        idx.ingest_paths(&paths, false, |_| {}).unwrap();
        assert_eq!(idx.len(), 3);

        let key = CpgKey {
            chrom: b"chr1".to_vec(),
            start: 1,
            end: 3,
        };
        let stats = idx.lookup(&key).unwrap();
        assert_eq!(stats.count, 2);
        assert_eq!(stats.het, 1);
        assert_eq!(stats.hom, 1);
        assert_eq!(stats.ignore, 1);
        assert_eq!(stats.confounding, 1);
        assert_eq!(stats.hom_created, 1);
        assert_eq!(stats.de_novo, 1);
        assert_eq!(stats.offset_cpg, 0);

        let rare = CpgKey {
            chrom: b"chr1".to_vec(),
            start: 10,
            end: 12,
        };
        let rare_stats = idx.lookup(&rare).unwrap();
        assert_eq!(rare_stats.de_novo, 1);
        assert_eq!(rare_stats.offset_cpg, 1);
        assert_eq!(rare_stats.hom_created, 0);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn index_counts_bed3() {
        let dir = temp_dir();
        write_bed(&dir.join("a.bed"), "chr1\t1\t3\nchr1\t10\t12\n");
        write_bed(&dir.join("b.bed"), "chr1\t1\t3\nchr1\t20\t22\n");

        let mut idx = Index::new_small();
        let paths = vec![
            dir.join("a.bed").to_string_lossy().into_owned(),
            dir.join("b.bed").to_string_lossy().into_owned(),
        ];
        idx.ingest_paths(&paths, false, |_| {}).unwrap();
        assert_eq!(idx.len(), 3);

        let stats = idx
            .lookup(&CpgKey {
                chrom: b"chr1".to_vec(),
                start: 1,
                end: 3,
            })
            .unwrap();
        assert_eq!(stats.count, 2);
        assert_eq!(stats.het, 0);
        assert_eq!(stats.hom, 0);
        assert_eq!(
            stats.ignore + stats.confounding + stats.non_confounding + stats.ambiguous,
            0
        );

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn index_bed3_duplicate_rows() {
        let dir = temp_dir();
        write_bed(&dir.join("a.bed"), "chr1\t5\t7\nchr1\t5\t7\n");

        let mut idx = Index::new_small();
        idx.ingest_path(&dir.join("a.bed")).unwrap();
        let stats = idx
            .lookup(&CpgKey {
                chrom: b"chr1".to_vec(),
                start: 5,
                end: 7,
            })
            .unwrap();
        assert_eq!(stats.count, 2);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn lookup_does_not_intern_unknown() {
        let idx = Index::new_small();
        assert!(idx
            .lookup(&CpgKey {
                chrom: b"chrZ".to_vec(),
                start: 1,
                end: 3,
            })
            .is_none());
        assert_eq!(idx.chrom.len(), 0);
    }

    #[test]
    fn add_observation_rejects_unknown_labels() {
        let mut idx = Index::new_small();
        assert!(idx
            .add_observation(b"chr1", 1, 99, CLASS_IGNORE)
            .is_err());
        assert!(idx
            .add_observation(b"chr1", 1, GENOTYPE_HET, 99)
            .is_err());
        assert!(idx
            .add_observation(b"chr1", 1, GENOTYPE_HET, CLASS_AMBIGUOUS)
            .is_ok());
        assert!(idx
            .add_observation(b"chr1", 1, GENOTYPE_HOM, CLASS_NON_CONFOUNDING)
            .is_ok());
        assert!(idx
            .add_observation(b"chr1", 1, GENOTYPE_HET, CLASS_CONFOUNDING)
            .is_ok());
    }

    #[test]
    fn seed_largest_orders_by_size() {
        let dir = temp_dir();
        write_bed(&dir.join("small.bed"), "chr1\t1\t3\n");
        write_bed(
            &dir.join("large.bed"),
            "chr1\t10\t12\nchr1\t20\t22\nchr1\t30\t32\n",
        );
        let paths = vec![
            dir.join("small.bed").to_string_lossy().into_owned(),
            dir.join("large.bed").to_string_lossy().into_owned(),
        ];
        let ordered = seed_order_by_size(paths.clone());
        assert_eq!(ordered[0], paths[1]);
        assert_eq!(ordered[1], paths[0]);

        let with_missing = seed_order_by_size(vec![
            dir.join("missing.bed").to_string_lossy().into_owned(),
            paths[1].clone(),
        ]);
        assert_eq!(with_missing[0], paths[1]);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn seed_largest_count_parity() {
        let dir = temp_dir();
        write_bed(
            &dir.join("a.bed"),
            "chr1\t1\t3\ttrue\tignore\tfalse\tfalse\thom\nchr1\t10\t12\tfalse\tambiguous\ttrue\ttrue\thet\n",
        );
        write_bed(
            &dir.join("b.bed"),
            "chr1\t1\t3\tfalse\tconfounding\ttrue\tfalse\thet\nchr2\t20\t22\tfalse\tnon-confounding\tfalse\tfalse\thom\n",
        );
        let paths = vec![
            dir.join("a.bed").to_string_lossy().into_owned(),
            dir.join("b.bed").to_string_lossy().into_owned(),
        ];

        let mut plain = Index::new_small();
        plain.ingest_paths(&paths, false, |_| {}).unwrap();
        let mut seeded = Index::new_small();
        seeded.ingest_paths(&paths, true, |_| {}).unwrap();
        assert_eq!(plain.len(), seeded.len());

        for start in [1, 10] {
            let key = CpgKey {
                chrom: b"chr1".to_vec(),
                start,
                end: start + 2,
            };
            assert_eq!(plain.lookup(&key), seeded.lookup(&key));
        }
        let key2 = CpgKey {
            chrom: b"chr2".to_vec(),
            start: 20,
            end: 22,
        };
        assert_eq!(plain.lookup(&key2), seeded.lookup(&key2));

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn mixed_bed3_and_methylfix_same_key() {
        let dir = temp_dir();
        write_bed(
            &dir.join("mix.bed"),
            "chr1\t1\t3\nchr1\t1\t3\ttrue\tignore\tfalse\tfalse\thom\n",
        );
        let mut idx = Index::new_small();
        idx.ingest_path(&dir.join("mix.bed")).unwrap();
        let stats = idx
            .lookup(&CpgKey {
                chrom: b"chr1".to_vec(),
                start: 1,
                end: 3,
            })
            .unwrap();
        assert_eq!(stats.count, 2);
        assert_eq!(stats.hom, 1);
        assert_eq!(stats.het, 0);
        assert_eq!(stats.ignore, 1);
        assert_eq!(stats.hom_created, 1);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ingest_paths_progress_events() {
        let dir = temp_dir();
        write_bed(
            &dir.join("a.bed"),
            "chr1\t1\t3\tfalse\tignore\tfalse\tfalse\thom\n",
        );
        let path = dir.join("a.bed").to_string_lossy().into_owned();
        let events = std::rc::Rc::new(std::cell::RefCell::new(Vec::new()));
        let sink = events.clone();
        let mut idx = Index::new_small();
        idx.ingest_paths(&[path.clone()], false, move |p| {
            sink.borrow_mut().push(p);
        })
        .unwrap();
        let events = events.borrow();
        assert_eq!(events.len(), 2);
        assert!(!events[0].done);
        assert_eq!(events[0].index, 1);
        assert_eq!(events[0].total, 1);
        assert_eq!(events[0].path, path);
        assert!(events[1].done);
        assert_eq!(events[1].sites, 1);
        assert_eq!(events[1].new_sites, 1);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ingest_gzip_file() {
        let dir = temp_dir();
        let path = dir.join("sample.bed.gz");
        {
            let f = std::fs::File::create(&path).unwrap();
            let mut gz = GzEncoder::new(f, Compression::default());
            gz.write_all(b"chr1\t100\t102\ttrue\tconfounding\tfalse\ttrue\thet\n")
                .unwrap();
            gz.finish().unwrap();
        }
        let mut idx = Index::new_small();
        idx.ingest_path(&path).unwrap();
        assert_eq!(idx.len(), 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ingest_field_count_error_message() {
        let dir = temp_dir();
        write_bed(
            &dir.join("bad.bed"),
            "chr1\t1\t3\t.\tunimpacted\theterozygous\n",
        );
        let mut idx = Index::new_small();
        let err = idx.ingest_path(&dir.join("bad.bed")).unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("expected 3 (BED) or 8 (methylfix)"),
            "{msg}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ingest_invalid_width_error_message() {
        let dir = temp_dir();
        write_bed(
            &dir.join("bad.bed"),
            "chr1\t10\t13\tfalse\tignore\tfalse\tfalse\thet\n",
        );
        let mut idx = Index::new_small();
        let err = idx.ingest_path(&dir.join("bad.bed")).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("expected end 12"), "{msg}");
        assert!(msg.contains("width 2"), "{msg}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ingest_decreasing_starts_sorted_output() {
        let dir = temp_dir();
        // Decreasing / unsorted within chr1, plus a duplicate of start 10.
        write_bed(
            &dir.join("a.bed"),
            "chr1\t30\t32\nchr1\t10\t12\nchr1\t20\t22\nchr1\t10\t12\n",
        );
        let mut idx = Index::new_small();
        idx.ingest_path(&dir.join("a.bed")).unwrap();
        assert_eq!(idx.len(), 3);

        assert_eq!(
            idx.lookup(&CpgKey {
                chrom: b"chr1".to_vec(),
                start: 10,
                end: 12,
            })
            .unwrap()
            .count,
            2
        );
        assert_eq!(
            idx.lookup(&CpgKey {
                chrom: b"chr1".to_vec(),
                start: 20,
                end: 22,
            })
            .unwrap()
            .count,
            1
        );
        assert_eq!(
            idx.lookup(&CpgKey {
                chrom: b"chr1".to_vec(),
                start: 30,
                end: 32,
            })
            .unwrap()
            .count,
            1
        );

        let out = dir.join("out.tsv");
        idx.write_tsv(&out).unwrap();
        let text = std::fs::read_to_string(&out).unwrap();
        let starts: Vec<i32> = text
            .lines()
            .skip(1)
            .map(|l| l.split('\t').nth(1).unwrap().parse().unwrap())
            .collect();
        assert_eq!(starts, [10, 20, 30]);
        assert_eq!(idx.len(), 0);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn load_tsv_seeds_counts() {
        let dir = temp_dir();
        let header = std::str::from_utf8(TALLY_HEADER).unwrap();
        write_bed(
            &dir.join("base.tsv"),
            &format!("{header}\nchr1\t1\t3\t2\t1\t1\t1\t1\t0\t0\t1\t0\t0\n"),
        );
        let mut idx = Index::new_small();
        idx.load_tsv(&dir.join("base.tsv")).unwrap();
        assert_eq!(idx.len(), 1);
        let stats = idx
            .lookup(&CpgKey {
                chrom: b"chr1".to_vec(),
                start: 1,
                end: 3,
            })
            .unwrap();
        assert_eq!(stats.count, 2);
        assert_eq!(stats.het, 1);
        assert_eq!(stats.hom, 1);
        assert_eq!(stats.ignore, 1);
        assert_eq!(stats.confounding, 1);
        assert_eq!(stats.hom_created, 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn load_tsv_plus_ingest_matches_oneshot() {
        let dir = temp_dir();
        write_bed(
            &dir.join("a.bed"),
            "chr1\t1\t3\tfalse\tignore\tfalse\tfalse\thet\n",
        );
        write_bed(
            &dir.join("b.bed"),
            "chr1\t1\t3\tfalse\tconfounding\tfalse\tfalse\thom\nchr1\t10\t12\tfalse\tignore\tfalse\tfalse\thet\n",
        );

        let mut oneshot = Index::new_small();
        oneshot.ingest_path(&dir.join("a.bed")).unwrap();
        oneshot.ingest_path(&dir.join("b.bed")).unwrap();
        let oneshot_out = dir.join("oneshot.tsv");
        oneshot.write_tsv(&oneshot_out).unwrap();

        let mut partial = Index::new_small();
        partial.ingest_path(&dir.join("a.bed")).unwrap();
        let base = dir.join("base.tsv");
        partial.write_tsv(&base).unwrap();

        let mut updated = Index::new_small();
        updated.load_tsv(&base).unwrap();
        updated.ingest_path(&dir.join("b.bed")).unwrap();
        let updated_out = dir.join("updated.tsv");
        updated.write_tsv(&updated_out).unwrap();

        assert_eq!(
            std::fs::read_to_string(&oneshot_out).unwrap(),
            std::fs::read_to_string(&updated_out).unwrap()
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn load_tsv_rejects_duplicate_and_bad_header() {
        let dir = temp_dir();
        let header = std::str::from_utf8(TALLY_HEADER).unwrap();
        write_bed(
            &dir.join("dup.tsv"),
            &format!(
                "{header}\nchr1\t1\t3\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0\nchr1\t1\t3\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0\n"
            ),
        );
        let err = Index::new_small()
            .load_tsv(&dir.join("dup.tsv"))
            .unwrap_err();
        assert!(err.to_string().contains("duplicate site"), "{err}");

        write_bed(&dir.join("bad.tsv"), "not\ta\theader\n");
        let err = Index::new_small()
            .load_tsv(&dir.join("bad.tsv"))
            .unwrap_err();
        assert!(err.to_string().contains("expected tally header"), "{err}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn load_tsv_gzip() {
        let dir = temp_dir();
        let header = std::str::from_utf8(TALLY_HEADER).unwrap();
        let gz_path = dir.join("base.tsv.gz");
        {
            let f = std::fs::File::create(&gz_path).unwrap();
            let mut gz = GzEncoder::new(f, Compression::default());
            writeln!(
                gz,
                "{header}\nchr1\t1\t3\t1\t1\t0\t1\t0\t0\t0\t0\t0\t0"
            )
            .unwrap();
            gz.finish().unwrap();
        }
        let mut idx = Index::new_small();
        idx.load_tsv(&gz_path).unwrap();
        assert_eq!(
            idx.lookup(&CpgKey {
                chrom: b"chr1".to_vec(),
                start: 1,
                end: 3,
            })
            .unwrap()
            .count,
            1
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}
