use std::fs::{File, OpenOptions};
use std::io::{self, IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

/// Dual logger writing structured lines simultaneously to `stderr` and `<outdir>/run.log`.
#[derive(Clone)]
pub struct Logger {
    file: Arc<Mutex<Option<File>>>,
    is_tty: bool,
    start: Instant,
}

impl Default for Logger {
    fn default() -> Self {
        Self::new_stderr_only()
    }
}

impl Logger {
    pub fn new_stderr_only() -> Self {
        Self {
            file: Arc::new(Mutex::new(None)),
            is_tty: io::stderr().is_terminal(),
            start: Instant::now(),
        }
    }

    pub fn with_log_file(outdir: &Path) -> io::Result<Self> {
        std::fs::create_dir_all(outdir)?;
        let log_path = outdir.join("run.log");
        let f = OpenOptions::new()
            .create(true)
            .append(true)
            .open(log_path)?;
        Ok(Self {
            file: Arc::new(Mutex::new(Some(f))),
            is_tty: io::stderr().is_terminal(),
            start: Instant::now(),
        })
    }

    pub fn elapsed_secs(&self) -> f64 {
        self.start.elapsed().as_secs_f64()
    }

    pub fn is_tty(&self) -> bool {
        self.is_tty
    }

    fn emit(&self, level: &str, msg: &str) {
        let line = format!("{} [{}] {}\n", timestamp_now(), level, msg);
        let mut stderr = io::stderr().lock();
        let _ = stderr.write_all(line.as_bytes());
        let _ = stderr.flush();
        drop(stderr);
        if let Ok(mut guard) = self.file.lock() {
            if let Some(ref mut f) = *guard {
                let _ = f.write_all(line.as_bytes());
                let _ = f.flush();
            }
        }
    }

    pub fn info(&self, msg: &str) {
        self.emit("INFO", msg);
    }

    pub fn warn(&self, msg: &str) {
        self.emit("WARNING", msg);
    }

    pub fn error(&self, msg: &str) {
        self.emit("ERROR", msg);
    }

    pub fn output(&self, msg: &str) {
        self.emit("OUTPUT", msg);
    }

    pub fn progress(&self, stage: &str, total: u64) -> ProgressBar {
        ProgressBar::new(self.clone(), stage.to_string(), total)
    }
}

/// TTY-aware 24-character progress bar; logs clean 10% milestones when non-interactive (HPC).
pub struct ProgressBar {
    logger: Logger,
    stage: String,
    total: u64,
    last_milestone: u64,
    last_tty_draw: Instant,
    active_tty: bool,
}

impl ProgressBar {
    fn new(logger: Logger, stage: String, total: u64) -> Self {
        let active_tty = logger.is_tty();
        Self {
            logger,
            stage,
            total,
            last_milestone: 0,
            last_tty_draw: Instant::now() - std::time::Duration::from_secs(1),
            active_tty,
        }
    }

    pub fn update(&mut self, current: u64) {
        if self.total == 0 {
            return;
        }
        let clamped = current.min(self.total);
        let pct = (clamped as f64 / self.total as f64) * 100.0;
        if self.active_tty {
            if clamped < self.total && self.last_tty_draw.elapsed().as_millis() < 50 {
                return;
            }
            self.last_tty_draw = Instant::now();
            let bar = format_bar(pct);
            let line = format!(
                "\r{} [INFO] {} {} {:5.1}% ({}/{})",
                timestamp_now(),
                self.stage,
                bar,
                pct,
                fmt_commas(clamped),
                fmt_commas(self.total)
            );
            let mut stderr = io::stderr().lock();
            let _ = stderr.write_all(line.as_bytes());
            let _ = stderr.flush();
        } else {
            let milestone = (pct / 10.0).floor() as u64;
            if milestone > self.last_milestone && milestone < 10 {
                self.last_milestone = milestone;
                let bar = format_bar(pct);
                self.logger.info(&format!(
                    "{} {} {:5.1}% ({}/{})",
                    self.stage,
                    bar,
                    pct,
                    fmt_commas(clamped),
                    fmt_commas(self.total)
                ));
            }
        }
    }

    pub fn finish(&mut self, final_count: u64) {
        let total = if self.total == 0 { final_count } else { self.total };
        let pct = if total == 0 {
            100.0
        } else {
            (final_count.min(total) as f64 / total as f64) * 100.0
        };
        let bar = format_bar(pct);
        if self.active_tty {
            let mut stderr = io::stderr().lock();
            let _ = stderr.write_all(b"\r\x1b[2K");
            let _ = stderr.flush();
        }
        self.logger.info(&format!(
            "{} {} {:5.1}% ({}/{})",
            self.stage,
            bar,
            pct,
            fmt_commas(final_count),
            fmt_commas(total)
        ));
    }
}

fn format_bar(pct: f64) -> String {
    const WIDTH: usize = 24;
    let filled = ((pct / 100.0) * WIDTH as f64).round().clamp(0.0, WIDTH as f64) as usize;
    let mut s = String::with_capacity(WIDTH + 2);
    s.push('[');
    for i in 0..WIDTH {
        s.push(if i < filled { '=' } else { ' ' });
    }
    s.push(']');
    s
}

/// Format unsigned integer with thousands separators, e.g., `9,871`.
pub fn fmt_commas(n: u64) -> String {
    let s = n.to_string();
    let bytes = s.as_bytes();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, &b) in bytes.iter().enumerate() {
        if i > 0 && (bytes.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(b as char);
    }
    out
}

/// Format current local/UTC timestamp as `YYYY-MM-DD HH:MM:SS` without external crates.
pub fn timestamp_now() -> String {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let (y, m, d, hh, mm, ss) = civil_from_unix(secs);
    format!("{:04}-{:02}-{:02} {:02}:{:02}:{:02}", y, m, d, hh, mm, ss)
}

fn civil_from_unix(unix_secs: i64) -> (i64, u32, u32, u32, u32, u32) {
    let days = unix_secs.div_euclid(86_400);
    let rem = unix_secs.rem_euclid(86_400) as u32;
    let hh = rem / 3600;
    let mm = (rem % 3600) / 60;
    let ss = rem % 60;

    // Howard Hinnant's civil_from_days algorithm (exact proleptic Gregorian)
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = (z - era * 146_097) as u64;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let m = (if mp < 10 { mp + 3 } else { mp - 9 }) as u32;
    let year = if m <= 2 { y + 1 } else { y };
    (year, m, d, hh, mm, ss)
}

/// Expand leading `~` or `~/` to `$HOME`.
pub fn expand_tilde(path: &str) -> PathBuf {
    if path == "~" {
        if let Ok(home) = std::env::var("HOME") {
            return PathBuf::from(home);
        }
    } else if let Some(rest) = path.strip_prefix("~/") {
        if let Ok(home) = std::env::var("HOME") {
            return PathBuf::from(home).join(rest);
        }
    }
    PathBuf::from(path)
}

/// Parse a comma-separated list of paths OR `@list.txt` file-of-files (expanding `~`).
pub fn parse_file_list(spec: &str) -> Result<Vec<PathBuf>, String> {
    let trimmed = spec.trim();
    if trimmed.is_empty() {
        return Err("File list cannot be empty".to_string());
    }
    if let Some(list_path) = trimmed.strip_prefix('@') {
        let p = expand_tilde(list_path.trim());
        let text = std::fs::read_to_string(&p)
            .map_err(|e| format!("Failed to read file list '{}': {}", p.display(), e))?;
        let mut out = Vec::new();
        for line in text.lines() {
            let l = line.trim();
            if l.is_empty() || l.starts_with('#') {
                continue;
            }
            out.push(expand_tilde(l));
        }
        if out.is_empty() {
            return Err(format!("File list '{}' contains no file paths", p.display()));
        }
        return Ok(out);
    }

    let mut out = Vec::new();
    for item in trimmed.split(',') {
        let s = item.trim();
        if s.is_empty() {
            return Err(format!("Empty entry found in file list: '{}'", spec));
        }
        out.push(expand_tilde(s));
    }
    Ok(out)
}

/// Parse a human memory specification (e.g. `8G`, `4096M`, `512K`, or plain bytes) into bytes.
pub fn parse_mem_bytes(spec: &str) -> Result<usize, String> {
    let s = spec.trim();
    if s.is_empty() {
        return Err("Memory specification cannot be empty".to_string());
    }
    let last = s.as_bytes()[s.len() - 1];
    let (num_str, mult): (&str, u64) = match last {
        b'G' | b'g' => (&s[..s.len() - 1], 1024 * 1024 * 1024),
        b'M' | b'm' => (&s[..s.len() - 1], 1024 * 1024),
        b'K' | b'k' => (&s[..s.len() - 1], 1024),
        b'B' | b'b' => {
            if s.len() >= 2 {
                let prev = s.as_bytes()[s.len() - 2];
                match prev {
                    b'G' | b'g' => (&s[..s.len() - 2], 1024 * 1024 * 1024),
                    b'M' | b'm' => (&s[..s.len() - 2], 1024 * 1024),
                    b'K' | b'k' => (&s[..s.len() - 2], 1024),
                    _ => (&s[..s.len() - 1], 1),
                }
            } else {
                (&s[..s.len() - 1], 1)
            }
        }
        _ => (s, 1024 * 1024 * 1024), // bare integer defaults to GB
    };
    let val: f64 = num_str
        .trim()
        .parse()
        .map_err(|_| format!("Invalid memory size '{}': expected e.g. 8G or 4096M", spec))?;
    if !val.is_finite() || val <= 0.0 {
        return Err(format!("Memory size must be positive: '{}'", spec));
    }
    let bytes = (val * mult as f64) as u64;
    let clamped = bytes.max(256 * 1024 * 1024); // minimum 256 MiB
    Ok(clamped as usize)
}

/// Build a strictly sized Rayon thread pool respecting `-t/--threads`.
pub fn build_thread_pool(threads: usize) -> Result<rayon::ThreadPool, String> {
    let t = threads.max(1);
    rayon::ThreadPoolBuilder::new()
        .num_threads(t)
        .build()
        .map_err(|e| format!("Failed to initialize Rayon thread pool ({} threads): {}", t, e))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fmt_commas() {
        assert_eq!(fmt_commas(0), "0");
        assert_eq!(fmt_commas(999), "999");
        assert_eq!(fmt_commas(9871), "9,871");
        assert_eq!(fmt_commas(1_234_567_890), "1,234,567,890");
    }

    #[test]
    fn test_parse_mem_bytes() {
        assert_eq!(parse_mem_bytes("8G").unwrap(), 8 * 1024 * 1024 * 1024);
        assert_eq!(parse_mem_bytes("512M").unwrap(), 512 * 1024 * 1024);
        assert_eq!(parse_mem_bytes("4GB").unwrap(), 4 * 1024 * 1024 * 1024);
    }
}
