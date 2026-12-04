//! Integration: CLI smoke, karyotypic order golden, Go row-multiset parity.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn temp_dir(tag: &str) -> PathBuf {
    let mut d = std::env::temp_dir();
    d.push(format!(
        "rs-cpgset-it-{tag}-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir_all(&d).unwrap();
    d
}

fn rust_bin() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_rs-cpgset"))
}

fn write_file(path: &Path, content: &str) {
    fs::write(path, content).unwrap();
}

fn run_index(bin: &Path, fofn: &Path, output: &Path, seed: Option<&str>) -> std::process::Output {
    run_index_with_base(bin, fofn, output, seed, None)
}

fn run_index_with_base(
    bin: &Path,
    fofn: &Path,
    output: &Path,
    seed: Option<&str>,
    base: Option<&Path>,
) -> std::process::Output {
    let mut cmd = Command::new(bin);
    if let Some(b) = base {
        cmd.arg("-base").arg(b);
    }
    cmd.arg("-fofn").arg(fofn).arg("-output").arg(output);
    if let Some(s) = seed {
        cmd.arg("-seed").arg(s);
    }
    cmd.output().expect("failed to spawn rs-cpgset")
}

fn data_rows(path: &Path) -> Vec<String> {
    let text = fs::read_to_string(path).unwrap();
    text.lines()
        .skip(1)
        .filter(|l| !l.is_empty())
        .map(|s| s.to_string())
        .collect()
}

#[test]
fn cli_end_to_end_tiny_fixture() {
    let dir = temp_dir("tiny");
    write_file(&dir.join("a.bed"), "chr1\t1\t3\n");
    write_file(
        &dir.join("samples.fofn"),
        &format!("{}\n", dir.join("a.bed").display()),
    );
    let out = dir.join("out.tsv");
    let output = run_index(&rust_bin(), &dir.join("samples.fofn"), &out, None);
    assert!(
        output.status.success(),
        "stderr={}",
        String::from_utf8_lossy(&output.stderr)
    );
    let rows = data_rows(&out);
    assert_eq!(rows, ["chr1\t1\t3\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0"]);
    let err = String::from_utf8_lossy(&output.stderr);
    assert!(err.contains("processing 1 input files"), "{err}");
    assert!(err.contains("indexed 1 distinct CpG sites"), "{err}");
    assert!(err.contains("wrote genome-sorted"), "{err}");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_karyotypic_order_golden() {
    let dir = temp_dir("karyo");
    // Primary + a few trailing names from the plan golden list.
    let bed = "\
chrMT\t1\t3
chr10\t1\t3
chrM\t1\t3
chr2\t1\t3
chrY\t1\t3
chr1\t1\t3
chrX\t1\t3
chr22\t1\t3
1\t1\t3
chrEBV\t1\t3
";
    write_file(&dir.join("a.bed"), bed);
    write_file(
        &dir.join("samples.fofn"),
        &format!("{}\n", dir.join("a.bed").display()),
    );
    let out = dir.join("out.tsv");
    let output = run_index(&rust_bin(), &dir.join("samples.fofn"), &out, None);
    assert!(output.status.success());
    let rows = data_rows(&out);
    let chroms: Vec<&str> = rows
        .iter()
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    assert_eq!(
        chroms,
        [
            "chr1", "chr2", "chr10", "chr22", "chrX", "chrY", "chrM", "1", "chrEBV", "chrMT"
        ]
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_accepts_name_flag_forms() {
    let dir = temp_dir("flags");
    write_file(&dir.join("a.bed"), "chr1\t1\t3\n");
    let fofn = dir.join("samples.fofn");
    write_file(&fofn, &format!("{}\n", dir.join("a.bed").display()));
    let out = dir.join("out.tsv");

    let status = Command::new(rust_bin())
        .arg(format!("--fofn={}", fofn.display()))
        .arg(format!("-output={}", out.display()))
        .status()
        .unwrap();
    assert!(status.success());
    assert!(out.is_file());

    // Missing required flags → exit 2
    let missing = Command::new(rust_bin()).output().unwrap();
    assert_eq!(missing.status.code(), Some(2));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_base_update_matches_oneshot() {
    let dir = temp_dir("base");
    write_file(
        &dir.join("a.bed"),
        "chr1\t1\t3\tfalse\tignore\tfalse\tfalse\thet\n",
    );
    write_file(
        &dir.join("b.bed"),
        "chr1\t1\t3\tfalse\tconfounding\tfalse\tfalse\thom\nchr1\t10\t12\n",
    );
    write_file(
        &dir.join("a.fofn"),
        &format!("{}\n", dir.join("a.bed").display()),
    );
    write_file(
        &dir.join("b.fofn"),
        &format!("{}\n", dir.join("b.bed").display()),
    );
    write_file(
        &dir.join("all.fofn"),
        &format!(
            "{}\n{}\n",
            dir.join("a.bed").display(),
            dir.join("b.bed").display()
        ),
    );

    let oneshot = dir.join("oneshot.tsv");
    let oneshot_run = run_index(&rust_bin(), &dir.join("all.fofn"), &oneshot, None);
    assert!(
        oneshot_run.status.success(),
        "stderr={}",
        String::from_utf8_lossy(&oneshot_run.stderr)
    );

    let base = dir.join("base.tsv");
    let base_run = run_index(&rust_bin(), &dir.join("a.fofn"), &base, None);
    assert!(base_run.status.success());

    let updated = dir.join("updated.tsv");
    let update_run = run_index_with_base(
        &rust_bin(),
        &dir.join("b.fofn"),
        &updated,
        None,
        Some(&base),
    );
    assert!(
        update_run.status.success(),
        "stderr={}",
        String::from_utf8_lossy(&update_run.stderr)
    );
    let err = String::from_utf8_lossy(&update_run.stderr);
    assert!(err.contains("loaded 1 distinct CpG sites"), "{err}");

    assert_eq!(data_rows(&oneshot), data_rows(&updated));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_base_inplace_update() {
    let dir = temp_dir("inplace");
    write_file(&dir.join("a.bed"), "chr1\t1\t3\n");
    write_file(&dir.join("b.bed"), "chr1\t1\t3\nchr1\t10\t12\n");
    write_file(
        &dir.join("a.fofn"),
        &format!("{}\n", dir.join("a.bed").display()),
    );
    write_file(
        &dir.join("b.fofn"),
        &format!("{}\n", dir.join("b.bed").display()),
    );

    let table = dir.join("cohort.tsv");
    let first = run_index(&rust_bin(), &dir.join("a.fofn"), &table, None);
    assert!(first.status.success());

    let second = run_index_with_base(
        &rust_bin(),
        &dir.join("b.fofn"),
        &table,
        None,
        Some(&table),
    );
    assert!(
        second.status.success(),
        "stderr={}",
        String::from_utf8_lossy(&second.stderr)
    );
    let rows = data_rows(&table);
    assert_eq!(
        rows,
        [
            "chr1\t1\t3\t2\t0\t0\t0\t0\t0\t0\t0\t0\t0",
            "chr1\t10\t12\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0",
        ]
    );
    // Temp sibling should not remain after successful rename.
    let tmp_prefix = format!("{}.tmp.", table.display());
    let leftover: Vec<_> = fs::read_dir(&dir)
        .unwrap()
        .filter_map(|e| e.ok())
        .map(|e| e.path())
        .filter(|p| p.to_string_lossy().starts_with(&tmp_prefix))
        .collect();
    assert!(leftover.is_empty(), "leftover temps: {leftover:?}");
    let _ = fs::remove_dir_all(&dir);
}
