//! Lightweight progress reporting for the triplet scan (stderr only).

use std::io::{IsTerminal, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Condvar, Mutex};
use std::time::{Duration, Instant};

/// Shared counter that worker threads bump once per finished triplet.
pub struct Progress {
    total: u64,
    done: AtomicU64,
    finished: Mutex<bool>,
    wake: Condvar,
    start: Instant,
    label: String,
}

impl Progress {
    pub fn new(label: impl Into<String>, total: u64) -> Self {
        Progress {
            total,
            done: AtomicU64::new(0),
            finished: Mutex::new(false),
            wake: Condvar::new(),
            start: Instant::now(),
            label: label.into(),
        }
    }

    #[inline]
    pub fn inc(&self) {
        self.done.fetch_add(1, Ordering::Relaxed);
    }

    pub fn finish(&self) {
        *self.finished.lock().unwrap() = true;
        self.wake.notify_all();
    }

    /// Report until `finish` is called. On a terminal the line is redrawn in
    /// place every 250 ms; otherwise (e.g. stderr redirected to a log) a plain
    /// line is written at most every 30 s so logs stay readable.
    pub fn run_reporter(&self) {
        let tty = std::io::stderr().is_terminal();
        let tick = Duration::from_millis(250);
        let log_every = Duration::from_secs(30);
        let mut last_log = Instant::now();
        loop {
            // Wait one tick, but wake immediately when the scan finishes so
            // short runs are not delayed by the reporter.
            let guard = self.finished.lock().unwrap();
            let (guard, _) = self.wake.wait_timeout_while(guard, tick, |f| !*f).unwrap();
            if *guard {
                break;
            }
            drop(guard);
            if tty {
                self.draw(true);
            } else if last_log.elapsed() >= log_every {
                self.draw(false);
                last_log = Instant::now();
            }
        }
        self.draw(tty);
        if tty {
            eprintln!();
        }
    }

    fn draw(&self, in_place: bool) {
        let done = self.done.load(Ordering::Relaxed).min(self.total);
        let elapsed = self.start.elapsed().as_secs_f64();
        let frac = if self.total == 0 {
            1.0
        } else {
            done as f64 / self.total as f64
        };
        let eta = if done > 0 && done < self.total {
            format!(", ~{} left", fmt_secs(elapsed / frac - elapsed))
        } else {
            String::new()
        };
        let line = format!(
            "{}: {}/{} triplets ({:.1}%), {} elapsed{}",
            self.label,
            done,
            self.total,
            100.0 * frac,
            fmt_secs(elapsed),
            eta
        );
        let mut err = std::io::stderr().lock();
        if in_place {
            let _ = write!(err, "\r\x1b[2K{line}");
        } else {
            let _ = writeln!(err, "{line}");
        }
        let _ = err.flush();
    }
}

/// Human-friendly duration: `42s`, `3m05s`, `2h14m`.
pub fn fmt_secs(s: f64) -> String {
    let s = s.max(0.0).round() as u64;
    if s < 60 {
        format!("{s}s")
    } else if s < 3600 {
        format!("{}m{:02}s", s / 60, s % 60)
    } else {
        format!("{}h{:02}m", s / 3600, (s % 3600) / 60)
    }
}

/// Number of triplets the scan will visit.
pub fn triplet_count(n_seqs: usize, n_ref: Option<usize>) -> u64 {
    fn choose(n: u64, k: u64) -> u64 {
        if k > n {
            return 0;
        }
        (0..k).fold(1u64, |acc, i| acc * (n - i) / (i + 1))
    }
    match n_ref {
        Some(m) => n_seqs as u64 * choose(m as u64, 2),
        None => choose(n_seqs as u64, 3),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::TripletIdxGenerator;

    #[test]
    fn triplet_count_matches_generator() {
        for n in 0..9 {
            assert_eq!(
                triplet_count(n, None),
                TripletIdxGenerator::new(n, None).count() as u64
            );
            for m in 0..5 {
                assert_eq!(
                    triplet_count(n, Some(m)),
                    TripletIdxGenerator::new(n, Some(m)).count() as u64
                );
            }
        }
    }

    #[test]
    fn formats_durations() {
        assert_eq!(fmt_secs(42.0), "42s");
        assert_eq!(fmt_secs(185.0), "3m05s");
        assert_eq!(fmt_secs(8040.0), "2h14m");
    }
}
