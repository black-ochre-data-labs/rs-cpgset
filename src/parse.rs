//! Field parsing helpers for BED3 / methylfix CpG rows (crate-internal).

use crate::error::{Error, Result};
use crate::stats::{
    Classification, CohortStats, Genotype, CLASS_AMBIGUOUS, CLASS_AMBIGUOUS_BYTES,
    CLASS_CONFOUNDING, CLASS_CONFOUNDING_BYTES, CLASS_IGNORE, CLASS_IGNORE_BYTES,
    CLASS_NON_CONFOUNDING, CLASS_NON_CONFOUNDING_BYTES, GENOTYPE_HET, GENOTYPE_HET_BYTES,
    GENOTYPE_HOM, GENOTYPE_HOM_BYTES,
};

pub(crate) const MAX_LINE: usize = 1024 * 1024;
pub(crate) const SCAN_BUF: usize = 64 * 1024;
pub(crate) const BED_INTERVAL_WIDTH: i64 = 2;

pub(crate) const METHYLFIX_HEADER: &[u8] =
    b"chrom\tstart\tend\thom_created\tclassification\tde_novo\toffset_cpg\tgenotype";

/// Exact cohort tally TSV header (no trailing newline).
pub(crate) const TALLY_HEADER: &[u8] = b"chrom\tstart\tend\tcount\thet\thom\tignore\tconfounding\tnon_confounding\tambiguous\thom_created\tde_novo\toffset_cpg";

/// One data row from a previously written tally table.
#[derive(Debug, Clone)]
pub(crate) struct ParsedTallyRow {
    pub start: i32,
    pub stats: CohortStats,
}

/// Parsed observation fields ready to apply to the index (no chrom id yet).
#[derive(Debug, Clone, Copy)]
pub(crate) struct ParsedSite {
    pub start: i32,
    pub genotype: Genotype,
    pub classification: Classification,
    pub count_only: bool,
    pub hom_created: bool,
    pub de_novo: bool,
    pub offset_cpg: bool,
}

/// Split `line` on tabs into `fields`; returns field count (may exceed `fields.len()`).
pub(crate) fn split_tab_fields<'a, const N: usize>(
    line: &'a [u8],
    fields: &mut [&'a [u8]; N],
) -> usize {
    let mut n = 0usize;
    let mut start = 0usize;
    for i in 0..=line.len() {
        if i == line.len() || line[i] == b'\t' {
            if n < fields.len() {
                fields[n] = &line[start..i];
            }
            n += 1;
            start = i + 1;
        }
    }
    n
}

/// Parse one cohort tally data row (`chrom` + absolute counts).
pub(crate) fn parse_tally_fields<'a>(
    line: &'a [u8],
    source: &str,
    line_num: usize,
) -> Result<(&'a [u8], ParsedTallyRow)> {
    let mut fields: [&[u8]; 13] = [&[]; 13];
    let n = split_tab_fields(line, &mut fields);
    if n != 13 {
        return Err(Error::parse(
            source,
            line_num,
            format!("expected 13 tally tab-separated fields, got {n}"),
        ));
    }
    let start = parse_bed_coords(fields[1], fields[2], source, line_num)?;
    let stats = CohortStats {
        count: parse_u32_field(fields[3], "count", source, line_num)?,
        het: parse_u32_field(fields[4], "het", source, line_num)?,
        hom: parse_u32_field(fields[5], "hom", source, line_num)?,
        ignore: parse_u32_field(fields[6], "ignore", source, line_num)?,
        confounding: parse_u32_field(fields[7], "confounding", source, line_num)?,
        non_confounding: parse_u32_field(fields[8], "non_confounding", source, line_num)?,
        ambiguous: parse_u32_field(fields[9], "ambiguous", source, line_num)?,
        hom_created: parse_u32_field(fields[10], "hom_created", source, line_num)?,
        de_novo: parse_u32_field(fields[11], "de_novo", source, line_num)?,
        offset_cpg: parse_u32_field(fields[12], "offset_cpg", source, line_num)?,
    };
    Ok((fields[0], ParsedTallyRow { start, stats }))
}

fn parse_u32_field(
    field: &[u8],
    name: &str,
    source: &str,
    line_num: usize,
) -> Result<u32> {
    let n = parse_int_bytes(field).map_err(|e| {
        Error::parse(
            source,
            line_num,
            format!("invalid {name} \"{}\": {e}", escape_field(field)),
        )
    })?;
    if n < 0 {
        return Err(Error::parse(
            source,
            line_num,
            format!("{name} must be non-negative, got {n}"),
        ));
    }
    u32::try_from(n).map_err(|_| {
        Error::parse(
            source,
            line_num,
            format!("{name} {n} does not fit in uint32"),
        )
    })
}

/// Parse one data line into coordinates and tallies (chromosome left to caller).
pub(crate) fn parse_line_fields<'a>(
    line: &'a [u8],
    source: &str,
    line_num: usize,
) -> Result<(&'a [u8], ParsedSite)> {
    let mut fields: [&[u8]; 8] = [&[]; 8];
    let n = split_tab_fields(line, &mut fields);
    match n {
        3 => {
            let start = parse_bed_coords(fields[1], fields[2], source, line_num)?;
            Ok((
                fields[0],
                ParsedSite {
                    start,
                    genotype: GENOTYPE_HET,
                    classification: CLASS_IGNORE,
                    count_only: true,
                    hom_created: false,
                    de_novo: false,
                    offset_cpg: false,
                },
            ))
        }
        8 => {
            let start = parse_bed_coords(fields[1], fields[2], source, line_num)?;
            let hom_created = parse_bool_bytes(fields[3]).map_err(|e| {
                Error::parse(source, line_num, format!("hom_created: {e}"))
            })?;
            let classification = parse_class_bytes(fields[4])
                .map_err(|e| Error::parse(source, line_num, e))?;
            let de_novo = parse_bool_bytes(fields[5])
                .map_err(|e| Error::parse(source, line_num, format!("de_novo: {e}")))?;
            let offset_cpg = parse_bool_bytes(fields[6]).map_err(|e| {
                Error::parse(source, line_num, format!("offset_cpg: {e}"))
            })?;
            let genotype = parse_genotype_bytes(fields[7])
                .map_err(|e| Error::parse(source, line_num, e))?;
            Ok((
                fields[0],
                ParsedSite {
                    start,
                    genotype,
                    classification,
                    count_only: false,
                    hom_created,
                    de_novo,
                    offset_cpg,
                },
            ))
        }
        _ => Err(Error::parse(
            source,
            line_num,
            format!("expected 3 (BED) or 8 (methylfix) tab-separated fields, got {n}"),
        )),
    }
}

pub(crate) fn parse_bed_coords(
    start_field: &[u8],
    end_field: &[u8],
    source: &str,
    line_num: usize,
) -> Result<i32> {
    let start_i64 = parse_int_bytes(start_field).map_err(|e| {
        Error::parse(
            source,
            line_num,
            format!("invalid start \"{}\": {e}", escape_field(start_field)),
        )
    })?;
    let end_i64 = parse_int_bytes(end_field).map_err(|e| {
        Error::parse(
            source,
            line_num,
            format!("invalid end \"{}\": {e}", escape_field(end_field)),
        )
    })?;
    let want_end = start_i64 + BED_INTERVAL_WIDTH;
    if end_i64 != want_end {
        return Err(Error::parse(
            source,
            line_num,
            format!("expected end {want_end} (width {BED_INTERVAL_WIDTH}), got {end_i64}"),
        ));
    }
    i32::try_from(start_i64).map_err(|_| {
        Error::parse(
            source,
            line_num,
            format!("start {start_i64} does not fit in int32"),
        )
    })
}

pub(crate) fn parse_int_bytes(b: &[u8]) -> std::result::Result<i64, String> {
    if b.is_empty() {
        return Err("empty".to_string());
    }
    let (neg, digits) = if b[0] == b'-' {
        if b.len() == 1 {
            return Err("empty".to_string());
        }
        (true, &b[1..])
    } else {
        (false, b)
    };
    let mut n: i64 = 0;
    for &c in digits {
        if !(b'0'..=b'9').contains(&c) {
            return Err(format!("invalid integer \"{}\"", escape_field(digits)));
        }
        n = n.wrapping_mul(10).wrapping_add(i64::from(c - b'0'));
    }
    if neg {
        n = n.wrapping_neg();
    }
    Ok(n)
}

pub(crate) fn parse_bool_bytes(b: &[u8]) -> std::result::Result<bool, String> {
    match b {
        b"true" => Ok(true),
        b"false" => Ok(false),
        _ => Err(format!("unknown boolean \"{}\"", escape_field(b))),
    }
}

pub(crate) fn parse_genotype_bytes(b: &[u8]) -> std::result::Result<Genotype, String> {
    if b == GENOTYPE_HET_BYTES {
        Ok(GENOTYPE_HET)
    } else if b == GENOTYPE_HOM_BYTES {
        Ok(GENOTYPE_HOM)
    } else {
        Err(format!("unknown genotype \"{}\"", escape_field(b)))
    }
}

pub(crate) fn parse_class_bytes(b: &[u8]) -> std::result::Result<Classification, String> {
    if b == CLASS_IGNORE_BYTES {
        Ok(CLASS_IGNORE)
    } else if b == CLASS_CONFOUNDING_BYTES {
        Ok(CLASS_CONFOUNDING)
    } else if b == CLASS_NON_CONFOUNDING_BYTES {
        Ok(CLASS_NON_CONFOUNDING)
    } else if b == CLASS_AMBIGUOUS_BYTES {
        Ok(CLASS_AMBIGUOUS)
    } else {
        Err(format!("unknown classification \"{}\"", escape_field(b)))
    }
}

pub(crate) fn trim_line(b: &[u8]) -> &[u8] {
    let mut b = b;
    while let Some((&last, rest)) = b.split_last() {
        if last == b'\n' || last == b'\r' {
            b = rest;
        } else {
            break;
        }
    }
    while let Some((&first, rest)) = b.split_first() {
        if first == b' ' || first == b'\t' {
            b = rest;
        } else {
            break;
        }
    }
    while let Some((&last, rest)) = b.split_last() {
        if last == b' ' || last == b'\t' {
            b = rest;
        } else {
            break;
        }
    }
    b
}

fn escape_field(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::{CLASS_CONFOUNDING, CLASS_IGNORE, GENOTYPE_HET, GENOTYPE_HOM};

    #[test]
    fn parse_methylfix_fields() {
        let line = b"chr1\t100\t102\ttrue\tconfounding\tfalse\ttrue\thet";
        let (chrom, site) = parse_line_fields(line, "test", 1).unwrap();
        assert_eq!(chrom, b"chr1");
        assert_eq!(site.start, 100);
        assert_eq!(site.genotype, GENOTYPE_HET);
        assert_eq!(site.classification, CLASS_CONFOUNDING);
        assert!(site.hom_created);
        assert!(!site.de_novo);
        assert!(site.offset_cpg);
        assert!(!site.count_only);
    }

    #[test]
    fn parse_bed3_fields() {
        let (chrom, site) = parse_line_fields(b"chr1\t100\t102", "test", 1).unwrap();
        assert_eq!(chrom, b"chr1");
        assert!(site.count_only);
        assert_eq!(site.start, 100);
        assert_eq!(site.genotype, GENOTYPE_HET);
        assert_eq!(site.classification, CLASS_IGNORE);
    }

    #[test]
    fn parse_line_errors() {
        let cases = [
            "chr1\t1\t3\tfalse\tignore\tfalse\tfalse\tbad",
            "chr1\t1\t3\tfalse\tbad\tfalse\tfalse\thet",
            "chr1\t1\t3\tmaybe\tignore\tfalse\tfalse\thom",
            "chr1\t1",
            "chr1\t1\t4\tfalse\tignore\tfalse\tfalse\thet",
        ];
        for line in cases {
            assert!(
                parse_line_fields(line.as_bytes(), "test", 1).is_err(),
                "expected error for {line:?}"
            );
        }
    }

    #[test]
    fn parse_field_count_message() {
        let err = parse_line_fields(
            b"chr1\t1\t3\t.\tunimpacted\theterozygous",
            "test",
            1,
        )
        .unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("expected 3 (BED) or 8 (methylfix)"),
            "{msg}"
        );
    }

    #[test]
    fn parse_invalid_width_message() {
        let err = parse_line_fields(
            b"chr1\t10\t13\tfalse\tignore\tfalse\tfalse\thet",
            "test",
            1,
        )
        .unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("expected end 12"), "{msg}");
        assert!(msg.contains("width 2"), "{msg}");
    }

    #[test]
    fn parse_rejects_plus_and_i32_overflow() {
        let err = parse_line_fields(b"chr1\t+10\t12", "test", 1).unwrap_err();
        assert!(err.to_string().contains("invalid start"), "{err}");

        let err = parse_line_fields(b"chr1\t2147483648\t2147483650", "test", 1).unwrap_err();
        assert!(err.to_string().contains("int32"), "{err}");
    }

    #[test]
    fn leading_zeros_ok() {
        let (_, site) = parse_line_fields(b"chr1\t0100\t0102", "test", 1).unwrap();
        assert_eq!(site.start, 100);
    }

    #[test]
    fn methylfix_hom_line() {
        let (_, site) =
            parse_line_fields(b"chr2\t50\t52\tfalse\tignore\ttrue\tfalse\thom", "test", 1)
                .unwrap();
        assert_eq!(site.genotype, GENOTYPE_HOM);
        assert_eq!(site.classification, CLASS_IGNORE);
        assert!(!site.hom_created);
        assert!(site.de_novo);
        assert!(!site.offset_cpg);
    }

    #[test]
    fn parse_tally_row() {
        let line =
            b"chr1\t1\t3\t2\t1\t1\t1\t0\t1\t0\t0\t1\t0";
        let (chrom, row) = parse_tally_fields(line, "test", 1).unwrap();
        assert_eq!(chrom, b"chr1");
        assert_eq!(row.start, 1);
        assert_eq!(row.stats.count, 2);
        assert_eq!(row.stats.het, 1);
        assert_eq!(row.stats.hom, 1);
        assert_eq!(row.stats.ignore, 1);
        assert_eq!(row.stats.non_confounding, 1);
        assert_eq!(row.stats.de_novo, 1);
    }

    #[test]
    fn parse_tally_rejects_bad_rows() {
        assert!(parse_tally_fields(b"chr1\t1\t3\t1", "test", 1).is_err());
        assert!(parse_tally_fields(
            b"chr1\t1\t4\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0",
            "test",
            1
        )
        .is_err());
        assert!(parse_tally_fields(
            b"chr1\t1\t3\t-1\t0\t0\t0\t0\t0\t0\t0\t0\t0",
            "test",
            1
        )
        .is_err());
    }
}
