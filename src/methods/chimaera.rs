//! The Chimaera detection method.

use std::collections::BTreeMap;

use crate::common::{calculate_chi2, Event, Triplet};
use crate::config::{get_bool_str, get_float, get_int};
use crate::stats::{chi2_sf, gaussian_filter1d};

pub struct Chimaera {
    pub win_size: usize,
    pub strip_gaps: bool,
    pub fixed_win_size: bool,
    pub num_var_sites: usize,
    pub frac_var_sites: f64,
    pub n_cols: usize,
}

impl Chimaera {
    pub fn from_settings(settings: &BTreeMap<String, String>, n_cols: usize) -> Self {
        let mut win_size = get_int(settings, "win_size", 60).unsigned_abs() as usize;
        let strip_gaps = get_bool_str(settings, "strip_gaps", "True", true);
        let fixed_win_size = get_bool_str(settings, "fixed_win_size", "True", true);
        let mut num_var_sites = get_int(settings, "num_var_sites", 60).unsigned_abs() as usize;
        let mut frac_var_sites = get_float(settings, "frac_var_sites", 0.1).abs();

        if win_size > n_cols {
            win_size = 200;
        }
        if !fixed_win_size {
            if num_var_sites == 0 {
                num_var_sites = 60;
            }
            if !(0.0..=1.0).contains(&frac_var_sites) {
                frac_var_sites = 0.1;
            }
        }

        Chimaera {
            win_size,
            strip_gaps,
            fixed_win_size,
            num_var_sites,
            frac_var_sites,
            n_cols,
        }
    }

    pub fn get_window_positions(comp_seq: &[u8], k: usize, win_size: usize) -> (Vec<u8>, Vec<u8>) {
        let half = win_size / 2;
        (
            comp_seq[k..half + k].to_vec(),
            comp_seq[k + half..k + win_size].to_vec(),
        )
    }

    pub fn compute_contingency_table(
        reg_left: &[u8],
        reg_right: &[u8],
        half_win_size: usize,
    ) -> [[i64; 3]; 3] {
        let count_r = reg_right.iter().filter(|&&v| v != 0).count() as i64;
        let count_l = reg_left.iter().filter(|&&v| v != 0).count() as i64;
        let h = half_win_size as i64;
        [
            [count_r, (h - count_r).abs(), h],
            [count_l, (h - count_l).abs(), h],
            [
                count_r + count_l,
                (h - count_r).abs() + (h - count_l).abs(),
                2 * h,
            ],
        ]
    }

    /// Compress an informative-site triplet into a 0/1 bitstring.
    pub fn compress_triplet_aln(new_aln: &[Vec<u8>]) -> Vec<u8> {
        let ncols = new_aln[0].len();
        let mut out = Vec::new();
        for i in 0..ncols {
            if new_aln[0][i] == new_aln[1][i] {
                out.push(0);
            } else if new_aln[0][i] == new_aln[2][i] {
                out.push(1);
            }
        }
        out
    }

    /// Adjust the range of nucleotide positions to match significant patterns.
    pub fn refine_nt(seq: &[u8], start: usize, end: usize) -> [usize; 2] {
        let mut adj: i64 = 0;
        let mut final0: Option<usize> = None;
        while start as i64 - adj >= 0 || start as i64 + adj < end as i64 {
            if start as i64 + adj < end as i64 {
                let idx = (start as i64 + adj) as usize;
                if seq[idx] == 1 {
                    final0 = Some(idx);
                    break;
                }
            }
            if start as i64 - adj > 0 {
                let idx = (start as i64 - adj) as usize;
                if seq[idx] == 1 {
                    final0 = Some(idx);
                    break;
                }
            }
            adj += 1;
        }
        let f0 = match final0 {
            Some(v) if v != 0 => v,
            _ => start,
        };

        let mut adj: i64 = 0;
        let mut final1: Option<usize> = None;
        while end as i64 - adj > start as i64 || end as i64 + adj < seq.len() as i64 {
            if end as i64 - adj > start as i64 {
                let idx = (end as i64 - adj) as usize;
                if seq[idx] == 1 {
                    final1 = Some(idx);
                    break;
                }
            }
            if end as i64 + adj <= seq.len() as i64 {
                let idx = end as i64 + adj;
                if idx < seq.len() as i64 && seq[idx as usize] == 1 {
                    final1 = Some(idx as usize);
                    break;
                }
            }
            adj += 1;
        }
        let f1 = match final1 {
            Some(v) if v != 0 => v,
            _ => end,
        };
        [f0, f1]
    }

    pub fn execute(&self, trp: &Triplet, fail: usize) -> Vec<Event> {
        let mut raw = Vec::new();
        let combos = [(0usize, 1usize, 2usize), (1, 2, 0), (2, 1, 0)];

        for run in combos {
            let mut chi2_values = vec![0.0f64; self.n_cols];
            let mut p_values = vec![1.0f64; self.n_cols];

            // Build the informative-site alignment and rearrange the rows.
            let info = &trp.info_sites_align;
            if info[0].is_empty() {
                continue;
            }
            let new_aln: Vec<Vec<u8>> = [run.0, run.1, run.2]
                .iter()
                .map(|&r| info[r].clone())
                .collect();
            let comp_seq = Self::compress_triplet_aln(&new_aln);
            if comp_seq.is_empty() {
                continue;
            }

            let mut win_size = trp.get_win_size(
                0,
                self.win_size,
                self.fixed_win_size,
                self.num_var_sites,
                self.frac_var_sites,
            ) as usize;
            let half = win_size / 2;

            if comp_seq.len() > win_size {
                for k in 0..(comp_seq.len() - win_size) {
                    let (reg_left, reg_right) = Self::get_window_positions(&comp_seq, k, win_size);
                    let table = Self::compute_contingency_table(&reg_left, &reg_right, half);
                    let f: [[f64; 3]; 3] = [
                        [table[0][0] as f64, table[0][1] as f64, table[0][2] as f64],
                        [table[1][0] as f64, table[1][1] as f64, table[1][2] as f64],
                        [table[2][0] as f64, table[2][1] as f64, table[2][2] as f64],
                    ];
                    let (chi2, p) = calculate_chi2(&f);
                    if let (Some(chi2), Some(p)) = (chi2, p) {
                        chi2_values[trp.poly_sites[k + half]] = chi2;
                        p_values[trp.poly_sites[k + half]] = p;
                    }
                    win_size = trp.get_win_size(
                        k,
                        self.win_size,
                        self.fixed_win_size,
                        self.num_var_sites,
                        self.frac_var_sites,
                    ) as usize;
                }
            }

            let chi2_values = gaussian_filter1d(&chi2_values, 1.5);

            let mut best = (0.0f64, 0usize);
            for (i, &value) in chi2_values.iter().enumerate() {
                if value > best.0 {
                    best = (value, i);
                }
            }

            let k = best.1;
            if chi2_sf(best.0, 1.0) < 0.05 / comp_seq.len() as f64 - win_size as f64 {
                let initial_window = win_size as i64;
                let mut left = best.1 as i64 - initial_window / 2;
                let mut right = best.1 as i64 + initial_window / 2;
                let mut fail_count = 0usize;
                let mut best_score = 0.0f64;

                while fail_count < fail {
                    let mut candidates: Vec<(&str, f64)> = Vec::new();
                    let mut el = left;
                    let mut er = right;
                    let mut cl = left;
                    let mut cr = right;

                    let half_win_size = (right - left) / 2;
                    let call = |l: i64, r: i64| -> Option<f64> {
                        let reg_left = comp_seq[l as usize..k].to_vec();
                        let reg_right = comp_seq[k..r as usize].to_vec();
                        let table = Self::compute_contingency_table(
                            &reg_left,
                            &reg_right,
                            half_win_size as usize,
                        );
                        let f: [[f64; 3]; 3] = [
                            [table[0][0] as f64, table[0][1] as f64, table[0][2] as f64],
                            [table[1][0] as f64, table[1][1] as f64, table[1][2] as f64],
                            [table[2][0] as f64, table[2][1] as f64, table[2][2] as f64],
                        ];
                        calculate_chi2(&f).0.filter(|&c| c != 0.0)
                    };

                    if left > 0 && right < chi2_values.len() as i64 - 1 {
                        el = left - 1;
                        er = right + 1;
                        if let Some(c) = call(el, er) {
                            candidates.push(("expand", c));
                        }
                    }
                    if left < k as i64 {
                        cl = left + 1;
                        if let Some(c) = call(cl, right) {
                            candidates.push(("contract_left", c));
                        }
                    }
                    if right > k as i64 {
                        cr = right - 1;
                        if let Some(c) = call(left, cr) {
                            candidates.push(("contract_right", c));
                        }
                    }

                    if candidates.is_empty() {
                        break;
                    }

                    let mut best_move = candidates[0].0;
                    let mut best_chi2 = candidates[0].1;
                    for c in candidates.iter().skip(1) {
                        if c.1 > best_chi2 {
                            best_chi2 = c.1;
                            best_move = c.0;
                        }
                    }
                    if best_chi2 > best_score {
                        best_score = best_chi2;
                    } else {
                        fail_count += 1;
                    }
                    match best_move {
                        "expand" => {
                            left = el;
                            right = er;
                        }
                        "contract_left" => left = cl,
                        "contract_right" => right = cr,
                        _ => {}
                    }
                }

                // Clamp to valid index range (issue #122).
                left = left.max(0);
                right = right.min(chi2_values.len() as i64 - 1);

                let left_peak = chi2_values[left as usize];
                let right_peak = chi2_values[right as usize];
                let midpoint = left - (left - right).div_euclid(2);
                let primary_breakpoint = if left_peak > right_peak {
                    left
                } else {
                    midpoint
                };
                let second_break = if primary_breakpoint == left {
                    midpoint
                } else {
                    right
                };
                let midpoint = second_break - (second_break - primary_breakpoint).div_euclid(2);

                let reg_left = comp_seq[primary_breakpoint as usize..midpoint as usize].to_vec();
                let reg_right = comp_seq[midpoint as usize..second_break as usize].to_vec();
                let table = Self::compute_contingency_table(
                    &reg_left,
                    &reg_right,
                    ((second_break - primary_breakpoint) / 2) as usize,
                );
                let f: [[f64; 3]; 3] = [
                    [table[0][0] as f64, table[0][1] as f64, table[0][2] as f64],
                    [table[1][0] as f64, table[1][1] as f64, table[1][2] as f64],
                    [table[2][0] as f64, table[2][1] as f64, table[2][2] as f64],
                ];
                let (chi2, _) = calculate_chi2(&f);
                let final_chi2 = match chi2 {
                    Some(c) if c != 0.0 => best_score.max(c),
                    _ => best_score,
                };
                let final_p = chi2_sf(final_chi2, 1.0);

                let aln_pos = Self::refine_nt(
                    &comp_seq,
                    primary_breakpoint as usize,
                    second_break as usize,
                );
                let rec_name = trp.names[run.0].clone();
                let parents = vec![trp.names[run.1].clone(), trp.names[run.2].clone()];
                raw.push(Event::new_int(
                    rec_name,
                    parents,
                    aln_pos[0] as i64,
                    aln_pos[1] as i64,
                    final_p,
                ));
            }
        }

        raw
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refine_nt_matches_python() {
        let seq: Vec<u8> = "00010000100111110001100110"
            .bytes()
            .map(|b| b - b'0')
            .collect();
        assert_eq!(Chimaera::refine_nt(&seq, 5, 18), [3, 19]);
    }

    #[test]
    fn compress_matches_python() {
        let aln = vec![b"TGTG".to_vec(), b"TTTT".to_vec(), b"GGGG".to_vec()];
        assert_eq!(Chimaera::compress_triplet_aln(&aln), vec![0, 1, 0, 1]);
    }

    #[test]
    fn window_positions_and_table() {
        let seq = vec![0u8, 0, 1, 0, 0, 1, 0, 1];
        let (l, r) = Chimaera::get_window_positions(&seq, 0, 4);
        assert_eq!(l, vec![0, 0]);
        assert_eq!(r, vec![1, 0]);

        let table = Chimaera::compute_contingency_table(&[0, 1], &[0, 0, 1], 5);
        assert_eq!(table, [[1, 4, 5], [1, 4, 5], [2, 8, 10]]);
        let table = Chimaera::compute_contingency_table(&[0, 1], &[1, 1, 1], 5);
        assert_eq!(table, [[3, 2, 5], [1, 4, 5], [4, 6, 10]]);
    }

    #[test]
    fn options_from_settings() {
        let settings: BTreeMap<String, String> = [
            ("win_size", "5"),
            ("strip_gaps", "False"),
            ("fixed_win_size", "True"),
            ("num_var_sites", "5"),
            ("frac_var_sites", "0.1"),
        ]
        .iter()
        .map(|(k, v)| (k.to_string(), v.to_string()))
        .collect();
        let ch = Chimaera::from_settings(&settings, 22);
        assert_eq!(ch.win_size, 5);
        assert!(!ch.strip_gaps);
        assert_eq!(ch.num_var_sites, 5);
    }
}
