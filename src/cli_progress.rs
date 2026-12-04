//! Progress display matching Go `cmd/build-cpg-index` (TTY bar and log lines).

use rs_cpgset::FileProgress;
use std::io::{self, Write};
use std::path::Path;
use std::time::Duration;

/// True when stderr is a character device (matches Go `os.ModeCharDevice`).
pub fn is_terminal() -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::FileTypeExt;
        return std::fs::metadata("/dev/fd/2")
            .map(|m| m.file_type().is_char_device())
            .unwrap_or(false);
    }
    #[cfg(not(unix))]
    {
        false
    }
}

/// Formats a single updating TTY progress line for `p`.
pub fn format_progress_line(p: &FileProgress) -> String {
    let pct = if p.total == 0 {
        0
    } else {
        (100.0 * p.index as f64 / p.total as f64) as i32
    };
    let fraction = if p.total == 0 {
        0.0
    } else {
        p.index as f64 / p.total as f64
    };
    let bar = progress_bar(fraction, 20);
    let name = Path::new(&p.path)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(p.path.as_str());
    if p.done {
        format!(
            "[{}/{}] {:3}% {} done {} ({}, {} new, {} total)",
            p.index,
            p.total,
            pct,
            bar,
            name,
            format_duration(p.elapsed),
            p.new_sites,
            p.sites
        )
    } else {
        format!(
            "[{}/{}] {:3}% {} processing {}",
            p.index, p.total, pct, bar, name
        )
    }
}

/// Renders a text progress bar of `width` cells for `fraction` in \[0, 1\].
pub fn progress_bar(mut fraction: f64, width: usize) -> String {
    if fraction < 0.0 {
        fraction = 0.0;
    }
    if fraction > 1.0 {
        fraction = 1.0;
    }
    let mut filled = (fraction * width as f64) as usize;
    if filled > width {
        filled = width;
    }
    let mut b = String::with_capacity(width + 2);
    b.push('[');
    for i in 0..width {
        if i < filled {
            b.push('=');
        } else if i == filled && filled < width {
            b.push('>');
        } else {
            b.push('.');
        }
    }
    b.push(']');
    b
}

/// Go `log.LstdFlags` timestamp: `YYYY/MM/DD HH:MM:SS` in local time.
pub fn log_timestamp() -> String {
    #[cfg(unix)]
    {
        unsafe {
            let t = libc::time(std::ptr::null_mut());
            let mut tm = std::mem::zeroed::<libc::tm>();
            if libc::localtime_r(&t, &mut tm).is_null() {
                return String::from("1970/01/01 00:00:00");
            }
            format!(
                "{:04}/{:02}/{:02} {:02}:{:02}:{:02}",
                tm.tm_year + 1900,
                tm.tm_mon + 1,
                tm.tm_mday,
                tm.tm_hour,
                tm.tm_min,
                tm.tm_sec
            )
        }
    }
    #[cfg(not(unix))]
    {
        String::from("1970/01/01 00:00:00")
    }
}

/// Writes a Go-style log line to stderr: `TIMESTAMP message\n`.
pub fn log_println(msg: &str) {
    let _ = writeln!(io::stderr(), "{} {}", log_timestamp(), msg);
}

/// Logs a non-TTY start or finish line for one file.
pub fn log_file_progress(p: &FileProgress) {
    if p.done {
        log_println(&format!(
            "[{}/{}] finished {} in {} ({} new sites, {} total in index)",
            p.index,
            p.total,
            p.path,
            format_duration(p.elapsed),
            p.new_sites,
            p.sites
        ));
    } else {
        log_println(&format!(
            "[{}/{}] processing {}",
            p.index, p.total, p.path
        ));
    }
}

/// Formats a Go-style duration after `Round(time.Second)` (`1m0s`, `12s`, …).
pub fn format_duration(d: Duration) -> String {
    // Go rounds half away from zero; Duration here is always non-negative.
    let nanos = d.as_nanos();
    let secs = ((nanos + 500_000_000) / 1_000_000_000) as i64;
    format_rounded_seconds(secs)
}

fn format_rounded_seconds(mut secs: i64) -> String {
    let neg = secs < 0;
    if neg {
        secs = -secs;
    }
    let h = secs / 3600;
    secs %= 3600;
    let m = secs / 60;
    let s = secs % 60;
    let mut out = String::new();
    if neg {
        out.push('-');
    }
    if h > 0 {
        out.push_str(&format!("{h}h{m}m{s}s"));
    } else if m > 0 {
        out.push_str(&format!("{m}m{s}s"));
    } else {
        out.push_str(&format!("{s}s"));
    }
    out
}

/// TTY / non-TTY progress reporter used by the CLI.
pub struct FileProgressDisplay {
    tty: bool,
    last_len: usize,
}

impl FileProgressDisplay {
    pub fn new() -> Self {
        Self {
            tty: is_terminal(),
            last_len: 0,
        }
    }

    pub fn report(&mut self, p: FileProgress) {
        if self.tty {
            let line = format_progress_line(&p);
            let padding = if self.last_len > line.len() {
                " ".repeat(self.last_len - line.len())
            } else {
                String::new()
            };
            self.last_len = line.len();
            let mut err = io::stderr().lock();
            if p.done {
                let _ = write!(err, "\r{line}{padding}\n");
                self.last_len = 0;
            } else {
                let _ = write!(err, "\r{line}{padding}");
            }
            let _ = err.flush();
            return;
        }
        log_file_progress(&p);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn format_progress_line_start_and_done() {
        let start = format_progress_line(&FileProgress {
            index: 3,
            total: 10,
            path: "/data/sample003.cpg.bed.gz".into(),
            done: false,
            elapsed: Duration::ZERO,
            sites: 0,
            new_sites: 0,
        });
        assert!(start.contains("[3/10]"), "{start}");
        assert!(start.contains(" 30%"), "{start}");
        assert!(start.contains("processing sample003.cpg.bed.gz"), "{start}");

        let done = format_progress_line(&FileProgress {
            index: 3,
            total: 10,
            path: "/data/sample003.cpg.bed.gz".into(),
            done: true,
            elapsed: Duration::from_secs(12),
            sites: 27_400_000,
            new_sites: 312_185,
        });
        assert!(done.contains("done sample003.cpg.bed.gz"), "{done}");
        assert!(done.contains("312185 new"), "{done}");
        assert!(done.contains("12s"), "{done}");
    }

    #[test]
    fn progress_bar_half() {
        assert_eq!(progress_bar(0.5, 10), "[=====>....]");
    }

    #[test]
    fn duration_matches_go_round_second() {
        assert_eq!(format_duration(Duration::from_secs(0)), "0s");
        assert_eq!(format_duration(Duration::from_secs(12)), "12s");
        assert_eq!(format_duration(Duration::from_secs(60)), "1m0s");
        assert_eq!(format_duration(Duration::from_secs(61)), "1m1s");
        assert_eq!(format_duration(Duration::from_secs(3600)), "1h0m0s");
        assert_eq!(format_duration(Duration::from_millis(500)), "1s");
        assert_eq!(format_duration(Duration::from_millis(1499)), "1s");
        assert_eq!(format_duration(Duration::from_millis(1500)), "2s");
    }
}
