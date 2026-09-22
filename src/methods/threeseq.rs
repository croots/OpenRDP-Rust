//! Wrapper around the bundled 3Seq binary.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use anyhow::{Context, Result};

use crate::common::{merge_breakpoints, Event, PyVal};
use crate::paths;

pub struct ThreeSeq {
    pub in_path: PathBuf,
}

impl ThreeSeq {
    pub fn new<P: AsRef<Path>>(in_path: P) -> Self {
        ThreeSeq {
            in_path: std::fs::canonicalize(in_path.as_ref())
                .unwrap_or_else(|_| in_path.as_ref().to_path_buf()),
        }
    }

    /// Run 3Seq and return the merged results.
    pub fn execute(&self) -> Result<Vec<Event>> {
        let bin = paths::three_seq_bin();
        let table = paths::three_seq_table();

        let tmp = tempfile::Builder::new()
            .prefix("openrdp_3seq_")
            .tempfile()
            .context("creating temporary file for 3Seq")?;
        let id = tmp.path().to_path_buf();
        // Keep the temp path alive (but do not delete the file) until the end.
        let keep = tmp.into_temp_path();

        let mut child = Command::new(&bin)
            .arg("-full")
            .arg(&self.in_path)
            .arg("-ptable")
            .arg(&table)
            .arg("-d")
            .arg("-id")
            .arg(&id)
            .stdin(Stdio::piped())
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
            .with_context(|| format!("spawning {}", bin.display()))?;
        if let Some(mut stdin) = child.stdin.take() {
            let _ = stdin.write_all(b"Y\n");
        }
        let _ = child.wait();

        let mut out_path = PathBuf::from(format!("{}.3s.rec", id.display()));
        if !out_path.exists() {
            out_path = PathBuf::from(format!("{}.3s.rec.csv", id.display()));
            if !out_path.exists() {
                return Ok(Vec::new());
            }
        }

        let result = self.parse_output(&out_path);
        drop(keep);
        result
    }

    /// Parse a 3Seq `.3s.rec` / `.3s.rec.csv` file.
    pub fn parse_output(&self, out_path: &Path) -> Result<Vec<Event>> {
        let text = std::fs::read_to_string(out_path)?;
        let delimiter = if out_path.to_string_lossy().ends_with(".csv") {
            ','
        } else {
            '\t'
        };

        let mut raw = Vec::new();
        for (idx, line) in text.lines().enumerate() {
            if idx == 0 {
                continue;
            }
            let values: Vec<String> = line
                .split(delimiter)
                .map(|s| s.trim().to_string())
                .collect();
            if values.len() < 13 {
                continue;
            }
            let rec = values[0].clone();
            let ps = vec![values[1].clone(), values[2].clone()];
            let corr_p_value = values[10].clone();

            for loc in &values[12..] {
                let parts: Vec<&str> = loc.split(" & ").collect();
                if parts.len() < 2 {
                    continue;
                }
                let start_pos: Vec<&str> = parts[0].split('-').collect();
                let end_pos: Vec<&str> = parts[1].split('-').collect();
                raw.push(Event {
                    recombinant: rec.clone(),
                    parents: ps.clone(),
                    start: PyVal::Str(start_pos[0].to_string()),
                    end: PyVal::Str(end_pos[end_pos.len() - 1].to_string()),
                    pvalue: PyVal::Str(corr_p_value.clone()),
                });
            }
        }

        Ok(merge_breakpoints(raw))
    }
}
