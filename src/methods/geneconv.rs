//! Wrapper around the bundled GENECONV binary.

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

use anyhow::{Context, Result};

use crate::common::{merge_breakpoints, Event, PyVal};
use crate::config::get_int;
use crate::paths;

pub struct GeneConv {
    pub gscale: i64,
    pub ignore_indels: bool,
    pub min_length: i64,
    pub min_poly: i64,
    pub min_score: i64,
    pub max_overlap: i64,
}

impl GeneConv {
    pub fn from_settings(settings: &BTreeMap<String, String>) -> Self {
        let gscale = get_int(settings, "mismatch_penalty", 1);
        let ignore_indels = match settings.get("indels_as_polymorphisms").map(|s| s.as_str()) {
            Some("True") => false,
            Some("False") => true,
            _ => false,
        };
        let min_length = get_int(settings, "min_len", 1);
        let min_poly = get_int(settings, "min_poly", 2);
        let min_score = get_int(settings, "min_score", 2);
        let max_overlap = get_int(settings, "max_num", 1);
        GeneConv {
            gscale,
            ignore_indels,
            min_length,
            min_poly,
            min_score,
            max_overlap,
        }
    }

    /// Run GENECONV and return the parsed results.
    pub fn execute(&self, in_path: &Path) -> Result<Vec<Event>> {
        // Clear any stale output files next to the binary.
        let bin_dir = paths::bin_dir().join("GENECONV");
        if let Ok(entries) = std::fs::read_dir(&bin_dir) {
            for entry in entries.flatten() {
                let p = entry.path();
                if matches!(
                    p.extension().and_then(|e| e.to_str()),
                    Some("frags") | Some("sum")
                ) {
                    let _ = std::fs::remove_file(p);
                }
            }
        }

        let real_in = std::fs::canonicalize(in_path)
            .with_context(|| format!("canonicalizing {}", in_path.display()))?;

        let cfg_path = std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join("geneconv.cfg");
        {
            let mut cfg = std::fs::File::create(&cfg_path)?;
            writeln!(cfg, "#GCONV_CONFIG")?;
            writeln!(cfg, "  -inputpath={}", real_in.display())?;
            if !self.ignore_indels {
                writeln!(cfg, "  -Indel_blocs")?;
            }
            writeln!(cfg, "  -Gscale={}", self.gscale)?;
            writeln!(cfg, "  -Minlength={}", self.min_length)?;
            writeln!(cfg, "  -Minnpoly={}", self.min_poly)?;
            writeln!(cfg, "  -Minscore={}", self.min_score)?;
            writeln!(cfg, "  -Maxoverlap={}", self.max_overlap)?;
        }
        let real_cfg = std::fs::canonicalize(&cfg_path).unwrap_or_else(|_| cfg_path.clone());

        let bin = paths::geneconv_bin();
        let _ = Command::new(&bin)
            .arg(format!("-Seqfile={}", in_path.display()))
            .arg(format!("-Config={}", real_cfg.display()))
            .arg("-nolog")
            .output();

        let _ = std::fs::remove_file(&cfg_path);

        let out_path = out_path_for(in_path);
        self.parse_output(&out_path)
    }

    /// Parse a `.frags` file produced by GENECONV.
    pub fn parse_output(&self, out_path: &Path) -> Result<Vec<Event>> {
        let text = match std::fs::read_to_string(out_path) {
            Ok(t) => t,
            Err(_) => return Ok(Vec::new()),
        };
        let mut raw = Vec::new();
        for line in text.lines() {
            if line.starts_with('#') {
                continue;
            }
            // Replicate the Python token filtering: drop non-alphanumeric tokens
            // from index 2 onward, then index into the resulting list.
            let mut parts: Vec<String> = line.split_whitespace().map(|s| s.to_string()).collect();
            if parts.len() < 6 {
                continue;
            }
            let filtered: Vec<String> = parts[2..]
                .iter()
                .filter(|item| item.chars().all(|c| c.is_alphanumeric() || c == '.'))
                .cloned()
                .collect();
            parts.truncate(2);
            parts.extend(filtered);

            let seqs: Vec<&str> = parts[1].split(';').collect();
            let rec_name = seqs[0].to_string();
            let parents = if seqs.len() == 2 {
                vec![seqs[1].to_string(), "-".to_string()]
            } else {
                vec!["-".to_string(), "-".to_string()]
            };
            let corr_p = parts[3].clone();
            let start = parts[4].parse::<i64>().unwrap_or(0);
            let end = parts[5].parse::<i64>().unwrap_or(0);
            raw.push(Event {
                recombinant: rec_name,
                parents,
                start: PyVal::Int(start),
                end: PyVal::Int(end),
                pvalue: PyVal::Str(corr_p),
            });
        }
        Ok(raw)
    }
}

fn out_path_for(in_path: &Path) -> PathBuf {
    let stem = in_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("out");
    in_path.with_file_name(format!("{stem}.frags"))
}

/// Merge helper exposed for symmetry with the Python module.
pub fn merge(results: Vec<Event>) -> Vec<Event> {
    merge_breakpoints(results)
}
