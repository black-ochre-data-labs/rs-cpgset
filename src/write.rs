//! TSV / gzip output for the cohort index.

use std::io::{BufWriter, Write};
use std::path::Path;

use crate::chrom_sort::chrom_cmp;
use crate::error::{Error, Result};
use crate::index::Index;
use crate::io::{open_output, Output};
use crate::parse::TALLY_HEADER;

/// Ensures buffered output is flushed and gzip finish runs on all paths.
struct TsvOut {
    buf: Option<BufWriter<Output>>,
}

impl TsvOut {
    fn new(out: Output) -> Self {
        Self {
            buf: Some(BufWriter::with_capacity(128 * 1024, out)),
        }
    }

    fn write_all(&mut self, data: &[u8]) -> Result<()> {
        self.buf
            .as_mut()
            .expect("TsvOut used after finish")
            .write_all(data)
            .map_err(|e| Error::io_context("write_tsv", e))
    }

    fn finish(mut self) -> Result<()> {
        let mut buf = self.buf.take().expect("TsvOut used after finish");
        buf.flush()
            .map_err(|e| Error::io_context("write_tsv: flush", e))?;
        match buf.into_inner() {
            Ok(out) => out
                .finish()
                .map_err(|e| Error::io_context("write_tsv: close", e))?,
            Err(e) => {
                return Err(Error::io_context("write_tsv: close", e.into_error()));
            }
        }
        Ok(())
    }
}

impl Drop for TsvOut {
    fn drop(&mut self) {
        if let Some(mut buf) = self.buf.take() {
            let _ = buf.flush();
        }
    }
}

#[inline]
fn append_u32(buf: &mut Vec<u8>, n: u32) {
    let mut itoa_buf = itoa::Buffer::new();
    buf.extend_from_slice(itoa_buf.format(n).as_bytes());
}

#[inline]
fn append_i32(buf: &mut Vec<u8>, n: i32) {
    let mut itoa_buf = itoa::Buffer::new();
    buf.extend_from_slice(itoa_buf.format(n).as_bytes());
}

#[inline]
fn append_i64(buf: &mut Vec<u8>, n: i64) {
    let mut itoa_buf = itoa::Buffer::new();
    buf.extend_from_slice(itoa_buf.format(n).as_bytes());
}

impl Index {
    /// Writes the cohort index genome-sorted to `path`, consuming site entries.
    /// Paths ending in `.gz` are gzip-compressed.
    pub fn write_tsv(&mut self, path: impl AsRef<Path>) -> Result<()> {
        let path = path.as_ref();
        let out = open_output(path)?;
        let mut w = TsvOut::new(out);

        w.write_all(TALLY_HEADER)?;
        w.write_all(b"\n")?;

        // Flush any pending novel sites so columns are fully sorted.
        for col in &mut self.columns {
            col.merge_pending();
        }

        let n = self.chrom.len();
        let mut chrom_ids: Vec<u32> = (0..n as u32).collect();
        chrom_ids.sort_by(|&a, &b| chrom_cmp(self.chrom.name(a), self.chrom.name(b)));

        let columns = std::mem::take(&mut self.columns);
        self.n_sites = 0;
        self.active_chrom = None;

        let mut line = Vec::with_capacity(128);
        for chrom_id in chrom_ids {
            let col = &columns[chrom_id as usize];
            let chrom = self.chrom.name(chrom_id);
            for (i, &start) in col.starts.iter().enumerate() {
                let s = &col.stats[i];
                let end = i64::from(start) + 2;

                line.clear();
                line.extend_from_slice(chrom);
                line.push(b'\t');
                append_i32(&mut line, start);
                line.push(b'\t');
                append_i64(&mut line, end);
                line.push(b'\t');
                append_u32(&mut line, s.count);
                line.push(b'\t');
                append_u32(&mut line, s.het);
                line.push(b'\t');
                append_u32(&mut line, s.hom);
                line.push(b'\t');
                append_u32(&mut line, s.ignore);
                line.push(b'\t');
                append_u32(&mut line, s.confounding);
                line.push(b'\t');
                append_u32(&mut line, s.non_confounding);
                line.push(b'\t');
                append_u32(&mut line, s.ambiguous);
                line.push(b'\t');
                append_u32(&mut line, s.hom_created);
                line.push(b'\t');
                append_u32(&mut line, s.de_novo);
                line.push(b'\t');
                append_u32(&mut line, s.offset_cpg);
                line.push(b'\n');
                w.write_all(&line)?;
            }
        }

        w.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::{CpgKey, Index};
    use crate::io::open_input;
    use crate::stats::{CLASS_IGNORE, GENOTYPE_HET, GENOTYPE_HOM};
    use std::io::Read;

    fn temp_dir() -> std::path::PathBuf {
        let mut d = std::env::temp_dir();
        d.push(format!(
            "rs-cpgset-write-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn read_tsv_lines(path: &Path) -> Vec<String> {
        let mut r = open_input(path).unwrap();
        let mut buf = String::new();
        r.read_to_string(&mut buf).unwrap();
        buf.lines().map(|s| s.to_string()).collect()
    }

    #[test]
    fn write_tsv_gzip() {
        let mut idx = Index::new_small();
        idx.add_observation(b"chr1", 1, GENOTYPE_HET, CLASS_IGNORE)
            .unwrap();

        let dir = temp_dir();
        let path = dir.join("cohort.tsv.gz");
        idx.write_tsv(&path).unwrap();

        let lines = read_tsv_lines(&path);
        assert_eq!(lines.len(), 2);
        assert_eq!(
            lines[0],
            "chrom\tstart\tend\tcount\thet\thom\tignore\tconfounding\tnon_confounding\tambiguous\thom_created\tde_novo\toffset_cpg"
        );
        assert_eq!(lines[1], "chr1\t1\t3\t1\t1\t0\t1\t0\t0\t0\t0\t0\t0");
        assert_eq!(idx.len(), 0);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn write_tsv_karyotypic_chrom_order() {
        let mut idx = Index::new_small();
        let sites = [
            ("chr10", 100),
            ("chrM", 100),
            ("chr2", 100),
            ("chrY", 100),
            ("chr1", 100),
            ("chrX", 100),
            ("chr22", 100),
            ("chrMT", 100),
        ];
        for (chrom, start) in sites {
            idx.add_observation(chrom.as_bytes(), start, GENOTYPE_HOM, CLASS_IGNORE)
                .unwrap();
        }

        let dir = temp_dir();
        let path = dir.join("order.tsv");
        idx.write_tsv(&path).unwrap();
        let lines = read_tsv_lines(&path);
        let chroms: Vec<&str> = lines[1..]
            .iter()
            .map(|l| l.split('\t').next().unwrap())
            .collect();
        assert_eq!(
            chroms,
            ["chr1", "chr2", "chr10", "chr22", "chrX", "chrY", "chrM", "chrMT"]
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn write_tsv_within_chrom_start_order() {
        let mut idx = Index::new_small();
        for start in [30, 10, 20] {
            idx.add_observation(b"chr1", start, GENOTYPE_HOM, CLASS_IGNORE)
                .unwrap();
        }
        let dir = temp_dir();
        let path = dir.join("starts.tsv");
        idx.write_tsv(&path).unwrap();
        let lines = read_tsv_lines(&path);
        let starts: Vec<i32> = lines[1..]
            .iter()
            .map(|l| l.split('\t').nth(1).unwrap().parse().unwrap())
            .collect();
        assert_eq!(starts, [10, 20, 30]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn gzip_in_plain_out_roundtrip_counts() {
        use flate2::write::GzEncoder;
        use flate2::Compression;
        use std::io::Write;

        let dir = temp_dir();
        let gz_path = dir.join("a.bed.gz");
        {
            let f = std::fs::File::create(&gz_path).unwrap();
            let mut gz = GzEncoder::new(f, Compression::default());
            gz.write_all(b"chr1\t1\t3\tfalse\tignore\tfalse\tfalse\thet\n")
                .unwrap();
            gz.finish().unwrap();
        }
        let mut idx = Index::new_small();
        idx.ingest_path(&gz_path).unwrap();
        let out = dir.join("out.tsv");
        idx.write_tsv(&out).unwrap();
        let lines = read_tsv_lines(&out);
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[1], "chr1\t1\t3\t1\t1\t0\t1\t0\t0\t0\t0\t0\t0");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn lookup_before_write_keys() {
        let mut idx = Index::new_small();
        idx.add_observation(b"chr1", 1, GENOTYPE_HET, CLASS_IGNORE)
            .unwrap();
        assert!(idx
            .lookup(&CpgKey {
                chrom: b"chr1".to_vec(),
                start: 1,
                end: 3,
            })
            .is_some());
    }
}
