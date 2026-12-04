//! File-of-filenames reader.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use crate::error::{Error, Result};

/// Reads a file-of-filenames: one BED path per line.
/// Blank lines and lines starting with `#` are skipped.
pub fn read_fofn<P: AsRef<Path>>(path: P) -> Result<Vec<String>> {
    let path = path.as_ref();
    let file = File::open(path).map_err(|e| Error::io(path, e))?;
    let reader = BufReader::new(file);

    let mut paths = Vec::new();
    for line_res in reader.lines() {
        let line =
            line_res.map_err(|e| Error::io_context(format!("{}: read", path.display()), e))?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        // Allow "path<TAB>comment" / "path comment" by taking the first field.
        let first = match line.find(['\t', ' ']) {
            Some(i) => &line[..i],
            None => line,
        };
        paths.push(first.to_string());
    }

    if paths.is_empty() {
        return Err(Error::EmptyFofn(path.to_path_buf()));
    }
    Ok(paths)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn read_fofn_skips_comments_and_cuts_fields() {
        let dir = tempfile_dir();
        let fofn = dir.join("samples.fofn");
        std::fs::write(
            &fofn,
            "# cohort beds\n\n/path/a.bed\n/path/b.bed\toptional comment\n",
        )
        .unwrap();

        let paths = read_fofn(&fofn).unwrap();
        assert_eq!(paths, vec!["/path/a.bed", "/path/b.bed"]);
    }

    #[test]
    fn read_fofn_empty_errors() {
        let dir = tempfile_dir();
        let fofn = dir.join("empty.fofn");
        std::fs::write(&fofn, "# only comments\n").unwrap();
        let err = read_fofn(&fofn).unwrap_err();
        assert!(err.to_string().contains("no input paths"), "{err}");
    }

    fn tempfile_dir() -> std::path::PathBuf {
        let mut dir = std::env::temp_dir();
        dir.push(format!(
            "rs-cpgset-fofn-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let mut marker = File::create(dir.join(".keep")).unwrap();
        let _ = marker.write_all(b"");
        dir
    }
}
