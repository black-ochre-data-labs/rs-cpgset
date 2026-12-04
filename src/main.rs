//! CLI for rs-cpgset (Rust port of build_cpg_index).

mod cli_progress;

use cli_progress::{format_duration, log_println, FileProgressDisplay};
use mimalloc::MiMalloc;
use rs_cpgset::{read_fofn, Index};
use std::env;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let flags = match parse_flags(&args) {
        Ok(f) => f,
        Err(code) => process::exit(code),
    };

    if flags.fofn.is_empty() {
        let _ = writeln!(io::stderr(), "error: -fofn is required");
        process::exit(2);
    }
    if flags.output.is_empty() {
        let _ = writeln!(io::stderr(), "error: -output is required");
        process::exit(2);
    }

    let paths = match read_fofn(&flags.fofn) {
        Ok(p) => p,
        Err(e) => {
            log_println(&e.to_string());
            process::exit(1);
        }
    };

    let seed_largest = flags.seed == "largest";
    if !flags.seed.is_empty() && !seed_largest {
        log_println(&format!(
            "unknown -seed value {:?} (supported: largest)",
            flags.seed
        ));
        process::exit(1);
    }

    log_println(&format!(
        "processing {} input files from {} (seed_largest={})",
        paths.len(),
        flags.fofn,
        seed_largest
    ));

    let mut index = Index::new();
    if !flags.base.is_empty() {
        let start = Instant::now();
        if let Err(e) = index.load_tsv(&flags.base) {
            log_println(&e.to_string());
            process::exit(1);
        }
        log_println(&format!(
            "loaded {} distinct CpG sites from {} in {}",
            index.len(),
            flags.base,
            format_duration(start.elapsed())
        ));
    }

    let mut progress = FileProgressDisplay::new();
    let start = Instant::now();
    if let Err(e) = index.ingest_paths(&paths, seed_largest, |p| progress.report(p)) {
        log_println(&e.to_string());
        process::exit(1);
    }
    log_println(&format!(
        "indexed {} distinct CpG sites in {}",
        index.len(),
        format_duration(start.elapsed())
    ));

    let start = Instant::now();
    if let Err(e) = write_output(&mut index, &flags.base, &flags.output) {
        log_println(&e.to_string());
        process::exit(1);
    }
    log_println(&format!(
        "wrote genome-sorted {} in {}",
        flags.output,
        format_duration(start.elapsed())
    ));
}

/// Write `output`, using a temp file + rename when updating in place (`base` == `output`).
fn write_output(index: &mut Index, base: &str, output: &str) -> Result<(), String> {
    if !base.is_empty() && same_path(base, output) {
        let tmp = temp_output_path(Path::new(output));
        index
            .write_tsv(&tmp)
            .map_err(|e| e.to_string())?;
        if let Err(e) = std::fs::rename(&tmp, output) {
            let _ = std::fs::remove_file(&tmp);
            return Err(format!("rename {} -> {}: {e}", tmp.display(), output));
        }
        return Ok(());
    }
    index.write_tsv(output).map_err(|e| e.to_string())
}

fn same_path(a: &str, b: &str) -> bool {
    let pa = Path::new(a);
    let pb = Path::new(b);
    if pa == pb {
        return true;
    }
    match (std::fs::canonicalize(pa), std::fs::canonicalize(pb)) {
        (Ok(ca), Ok(cb)) => ca == cb,
        _ => false,
    }
}

fn temp_output_path(output: &Path) -> PathBuf {
    let mut tmp = output.as_os_str().to_owned();
    tmp.push(format!(".tmp.{}", process::id()));
    PathBuf::from(tmp)
}

struct Flags {
    fofn: String,
    output: String,
    seed: String,
    base: String,
}

fn parse_flags(args: &[String]) -> Result<Flags, i32> {
    let mut fofn = String::new();
    let mut output = String::new();
    let mut seed = String::new();
    let mut base = String::new();
    let mut i = 0;
    while i < args.len() {
        let arg = &args[i];
        if arg == "-h" || arg == "--help" {
            print_usage();
            return Err(2);
        }
        if let Some(rest) = strip_flag(arg, "fofn") {
            fofn = take_value(rest, args, &mut i)?;
        } else if let Some(rest) = strip_flag(arg, "output") {
            output = take_value(rest, args, &mut i)?;
        } else if let Some(rest) = strip_flag(arg, "seed") {
            seed = take_value(rest, args, &mut i)?;
        } else if let Some(rest) = strip_flag(arg, "base") {
            base = take_value(rest, args, &mut i)?;
        } else if arg.starts_with('-') && arg != "-" {
            // Extra unknown flags / positionals ignored (Go flag behavior for extras).
            i += 1;
            continue;
        } else {
            i += 1;
            continue;
        }
        i += 1;
    }
    Ok(Flags {
        fofn,
        output,
        seed,
        base,
    })
}

/// Matches `-name`, `--name`, `-name=value`, `--name=value`.
fn strip_flag<'a>(arg: &'a str, name: &str) -> Option<Option<&'a str>> {
    let forms = [format!("-{name}"), format!("--{name}")];
    for form in &forms {
        if arg == form.as_str() {
            return Some(None);
        }
        let eq = format!("{form}=");
        if let Some(v) = arg.strip_prefix(&eq) {
            return Some(Some(v));
        }
    }
    None
}

fn take_value(inline: Option<&str>, args: &[String], i: &mut usize) -> Result<String, i32> {
    if let Some(v) = inline {
        return Ok(v.to_string());
    }
    if *i + 1 >= args.len() {
        print_usage();
        return Err(2);
    }
    *i += 1;
    Ok(args[*i].clone())
}

fn print_usage() {
    let _ = writeln!(
        io::stderr(),
        "Usage of rs-cpgset:\n\
         \x20 -base string\n\
         \x20 	optional prior cohort tally TSV to seed counts (plain or .gz)\n\
         \x20 -fofn string\n\
         \x20 	file-of-filenames: one BED path per line (required)\n\
         \x20 -output string\n\
         \x20 	output TSV path (required); may equal -base (in-place via temp+rename)\n\
         \x20 -seed string\n\
         \x20 	file seeding strategy: empty (fofn order) or \"largest\""
    );
}
