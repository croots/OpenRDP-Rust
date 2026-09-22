//! The RDP detection method.

use std::collections::BTreeMap;

use crate::common::{identify_recombinant, Event, Triplet};
use crate::config::{get_float, get_int};
use crate::stats::binom_logsf;

/// RDP method parameters.
pub struct RdpMethod {
    pub win_size: usize,
    pub reference: Option<String>,
    pub min_id: i64,
    pub max_id: i64,
    pub max_pvalues: f64,
    pub n_seqs: usize,
}

impl RdpMethod {
    pub fn from_settings(settings: &BTreeMap<String, String>, n_seqs: usize) -> Self {
        let raw_win = get_int(settings, "window_size", 30);
        let win_size = if raw_win < 0 {
            30usize
        } else {
            raw_win as usize
        };
        let reference = match settings.get("reference_sequence").map(|s| s.as_str()) {
            Some("None") | None => None,
            Some(s) => Some(s.to_string()),
        };
        let mut min_id = get_int(settings, "min_identity", 0);
        let max_id = get_int(settings, "max_identity", 100);

        if !(0..=100).contains(&min_id) {
            min_id = 0;
        }
        if !(0..=100).contains(&max_id) {
            min_id = 100;
        }
        let _ = get_float(settings, "max_pvalue", 0.05);

        RdpMethod {
            win_size,
            reference,
            min_id,
            max_id,
            max_pvalues: 100.0,
            n_seqs,
        }
    }

    /// Binary indicator vectors of identity for each pair.
    pub fn pairwise_identity(
        ab: (&[u8], &[u8]),
        bc: (&[u8], &[u8]),
        ac: (&[u8], &[u8]),
    ) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
        let f = |x: (&[u8], &[u8])| -> Vec<u8> {
            x.0.iter()
                .zip(x.1.iter())
                .map(|(a, b)| u8::from(a == b))
                .collect()
        };
        (f(ab), f(bc), f(ac))
    }

    /// Execute the RDP method for a single triplet.
    pub fn execute(&self, trp: &Triplet) -> Vec<Event> {
        let mut raw = Vec::new();
        if self.n_seqs < 3 {
            return raw;
        }
        // Total number of triplets, used for multiple-comparison adjustment.
        let g = (self.n_seqs * (self.n_seqs - 1) * (self.n_seqs - 2)) as f64 / 6.0;

        let info = &trp.info_sites_align;
        let ab = (&info[0][..], &info[1][..]);
        let bc = (&info[1][..], &info[2][..]);
        let ac = (&info[0][..], &info[2][..]);
        let (ab_id, bc_id, ac_id) = Self::pairwise_identity(ab, bc, ac);

        let percent_ident = [
            ab_id.iter().map(|&v| v as f64).sum::<f64>() / ab_id.len() as f64 * 100.0,
            bc_id.iter().map(|&v| v as f64).sum::<f64>() / bc_id.len() as f64 * 100.0,
            ac_id.iter().map(|&v| v as f64).sum::<f64>() / ac_id.len() as f64 * 100.0,
        ];

        let min_pid = percent_ident.iter().cloned().fold(f64::INFINITY, f64::min);
        let max_pid = percent_ident
            .iter()
            .cloned()
            .fold(f64::NEG_INFINITY, f64::max);
        if !(min_pid > self.min_id as f64 && max_pid < self.max_id as f64) {
            return raw;
        }

        let len_trp = info[0].len();
        if len_trp < self.win_size {
            return raw;
        }

        let mut regions = String::new();
        for i in 0..(len_trp - self.win_size) {
            let pid_ab = ab_id[i..i + self.win_size]
                .iter()
                .map(|&v| v as f64)
                .sum::<f64>()
                / self.win_size as f64
                * 100.0;
            let pid_bc = bc_id[i..i + self.win_size]
                .iter()
                .map(|&v| v as f64)
                .sum::<f64>()
                / self.win_size as f64
                * 100.0;
            let pid_ac = ac_id[i..i + self.win_size]
                .iter()
                .map(|&v| v as f64)
                .sum::<f64>()
                / self.win_size as f64
                * 100.0;
            regions.push(if pid_ac > pid_ab || pid_bc > pid_ab {
                '1'
            } else {
                '0'
            });
        }

        // Locate runs of 1s.
        let bytes = regions.as_bytes();
        let mut coords = Vec::new();
        let mut i = 0;
        while i < bytes.len() {
            if bytes[i] == b'1' {
                let start = i;
                while i < bytes.len() && bytes[i] == b'1' {
                    i += 1;
                }
                let end = i; // exclusive
                coords.push((start, end));
            } else {
                i += 1;
            }
        }

        let seq_a = &trp.sequences[0];
        let seq_b = &trp.sequences[1];
        let seq_c = &trp.sequences[2];
        let l = seq_a.len();

        for (x, y) in coords {
            let left = trp.info_sites[x];
            let right = trp.info_sites[y - 1];
            let n = right - left;
            if n == 0 {
                continue;
            }
            let mut m = 0usize;
            let mut p = 0usize;
            for i in 0..n {
                if seq_a[i] == seq_c[i] || seq_b[i] == seq_c[i] {
                    p += 1;
                    if i >= left && i < right {
                        m += 1;
                    }
                }
            }
            let p = p as f64 / l as f64;
            let pvalue = (g.ln() + (l as f64).ln() - (n as f64).ln()
                + binom_logsf(m as f64 - 1.0, n as f64, p))
            .exp();
            if pvalue != 0.0 {
                let (rec, parents) = identify_recombinant(trp, (left, right));
                raw.push(Event::new_int(
                    rec,
                    parents,
                    left as i64,
                    right as i64,
                    pvalue,
                ));
            }
        }

        raw
    }
}
