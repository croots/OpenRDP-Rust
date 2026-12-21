//! The MaxChi detection method.

use std::collections::BTreeMap;

use crate::common::{calculate_chi2, identify_recombinant, Event, Triplet};
use crate::config::{get_bool_str, get_float, get_int};
use crate::stats::{chi2_sf, gaussian_filter1d};

pub struct MaxChi {
    pub win_size: usize,
    pub max_pvalues: f64,
    pub strip_gaps: bool,
    pub fixed_win_size: bool,
    pub num_var_sites: usize,
    pub frac_var_sites: f64,
}

impl MaxChi {
    pub fn from_settings(settings: &BTreeMap<String, String>, n_cols: usize) -> Self {
        let mut win_size = get_int(settings, "win_size", 70).unsigned_abs() as usize;
        let max_pvalues = get_float(settings, "max_pvalue", 0.05).abs();
        let strip_gaps = get_bool_str(settings, "strip_gaps", "True", true);
        let fixed_win_size = get_bool_str(settings, "fixed_win_size", "True", true);
        let mut num_var_sites = get_int(settings, "num_var_sites", 70).unsigned_abs() as usize;
        let mut frac_var_sites = get_float(settings, "frac_var_sites", 0.1).abs();

        if win_size > n_cols {
            win_size = 200;
        }
        if num_var_sites == 0 {
            num_var_sites = 70;
        }
        if !(0.0..=1.0).contains(&frac_var_sites) {
            frac_var_sites = 0.1;
        }

        MaxChi {
            win_size,
            max_pvalues,
            strip_gaps,
            fixed_win_size,
            num_var_sites,
            frac_var_sites,
        }
    }

    /// Get the left and right halves of a window for a pair of sequences.
    pub fn get_window_positions(
        seq1: &[u8],
        seq2: &[u8],
        k: usize,
        l: usize,
        r: usize,
    ) -> (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>) {
        (
            seq1[l..k].to_vec(),
            seq2[l..k].to_vec(),
            seq1[k..r].to_vec(),
            seq2[k..r].to_vec(),
        )
    }

    /// 3x3 contingency table of matches/mismatches on either side of `k`.
    pub fn compute_contingency_table(
        reg1_right: &[u8],
        reg2_right: &[u8],
        reg1_left: &[u8],
        reg2_left: &[u8],
    ) -> [[f64; 3]; 3] {
        let left_matches = reg1_left
            .iter()
            .zip(reg2_left.iter())
            .filter(|(a, b)| a == b)
            .count() as f64;
        let left_mismatches = reg1_left.len() as f64 - left_matches;
        let right_matches = reg1_right
            .iter()
            .zip(reg2_right.iter())
            .filter(|(a, b)| a == b)
            .count() as f64;
        let right_mismatches = reg1_right.len() as f64 - right_matches;

        [
            [
                left_matches,
                left_mismatches,
                left_matches + left_mismatches,
            ],
            [
                right_matches,
                right_mismatches,
                right_matches + right_mismatches,
            ],
            [
                left_matches + right_matches,
                left_mismatches + right_mismatches,
                left_matches + right_matches + left_mismatches + right_mismatches,
            ],
        ]
    }

    /// Execute MaxChi for a single triplet.
    pub fn execute(&self, trp: &Triplet, fail: usize) -> Vec<Event> {
        let mut raw = Vec::new();
        let ncols = trp.sequences[0].len();
        let pairs = [(0usize, 1usize), (1, 2), (2, 0)];
        let mut chi2_values: Vec<Vec<f64>> = vec![vec![0.0; ncols]; 3];

        let k2 = self.win_size / 2;
        let poly_len = trp.poly_sites.len();
        let mut l_final: i64 = 0;

        for (pair, &(i, j)) in pairs.iter().enumerate() {
            // The scan runs in polymorphic-site coordinates: `k` is bounded by
            // `poly_len` and mapped back to the alignment through `poly_sites`,
            // so the windows must be cut from the polymorphic-site alignment,
            // not from the full sequences.
            let seq1 = &trp.poly_sites_align[i];
            let seq2 = &trp.poly_sites_align[j];
            let mut l = 0usize;
            let mut r = self.win_size;

            if poly_len >= k2 {
                let start = k2 as i64;
                let end = poly_len as i64 - k2 as i64;
                for k in start..end.max(start) {
                    let k = k as usize;
                    let (r1l, r2l, r1r, r2r) = Self::get_window_positions(seq1, seq2, k, l, r);
                    let table = Self::compute_contingency_table(&r1r, &r2r, &r1l, &r2l);
                    let (chi2, _) = calculate_chi2(&table);
                    if let Some(chi2) = chi2 {
                        if chi2 != 0.0 {
                            chi2_values[pair][trp.poly_sites[k + k2]] = chi2;
                        }
                    }
                    l += 1;
                    r += 1;
                }
            }
            l_final = l as i64;
        }

        for row in chi2_values.iter_mut() {
            *row = gaussian_filter1d(row, 1.5);
        }

        // Find the strongest peak across all pairs.
        let mut best = (0usize, 0.0f64, 0usize);
        for (pair, values) in chi2_values.iter().enumerate() {
            for (pos, &chi) in values.iter().enumerate() {
                if chi > best.1 {
                    best = (pair, chi, pos);
                }
            }
        }

        if l_final == 0 {
            return raw;
        }
        let l = l_final as f64;

        if chi2_sf(best.1, 1.0) < 0.05 / l {
            let initial_window = self.win_size as i64;
            let (i, j) = pairs[best.0];
            let seq1 = &trp.sequences[i];
            let seq2 = &trp.sequences[j];

            let ncols_i = ncols as i64;
            // Bound the starting window to the alignment. For a peak within half
            // a window of either end, the unbounded window starts at `left < 0`
            // or `right >= ncols`, and the contraction steps below then slice out
            // of range: a panic here, and a silent negative-index wrap-around
            // in the Python reference.
            let mut left = (best.2 as i64 - initial_window / 2).max(0);
            let mut right = (best.2 as i64 + initial_window / 2).min(ncols_i - 1);

            let mut fail_count = 0usize;
            let mut best_score = 0.0f64;

            while fail_count < fail {
                let mut candidates: Vec<(&str, f64)> = Vec::new();
                let mut el = left;
                let mut er = right;
                let mut cl = left;
                let mut cr = right;

                // expand left and right at the same time
                if left > 0 && right < ncols_i - 1 {
                    el = left - 1;
                    er = right + 1;
                    let (r1l, r2l, r1r, r2r) =
                        Self::get_window_positions(seq1, seq2, best.2, el as usize, er as usize);
                    let table = Self::compute_contingency_table(&r1r, &r2r, &r1l, &r2l);
                    if let Some(chi2) = calculate_chi2(&table).0 {
                        if chi2 != 0.0 {
                            candidates.push(("expand", chi2));
                        }
                    }
                }

                // contract left
                if left < best.2 as i64 {
                    cl = left + 1;
                    let (r1l, r2l, r1r, r2r) =
                        Self::get_window_positions(seq1, seq2, best.2, cl as usize, right as usize);
                    let table = Self::compute_contingency_table(&r1r, &r2r, &r1l, &r2l);
                    if let Some(chi2) = calculate_chi2(&table).0 {
                        if chi2 != 0.0 {
                            candidates.push(("contract_left", chi2));
                        }
                    }
                }

                // contract right
                if right > best.2 as i64 {
                    cr = right - 1;
                    let (r1l, r2l, r1r, r2r) =
                        Self::get_window_positions(seq1, seq2, best.2, left as usize, cr as usize);
                    let table = Self::compute_contingency_table(&r1r, &r2r, &r1l, &r2l);
                    if let Some(chi2) = calculate_chi2(&table).0 {
                        if chi2 != 0.0 {
                            candidates.push(("contract_right", chi2));
                        }
                    }
                }

                if candidates.is_empty() {
                    break;
                }

                // Python's max() returns the first maximum.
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
            right = right.min(ncols_i - 1);

            let left_peak = chi2_values[best.0][left as usize];
            let right_peak = chi2_values[best.0][right as usize];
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

            let (r1l, r2l, r1r, r2r) = Self::get_window_positions(
                seq1,
                seq2,
                midpoint as usize,
                primary_breakpoint as usize,
                second_break as usize,
            );
            let table = Self::compute_contingency_table(&r1r, &r2r, &r1l, &r2l);
            if let Some(chi2_b2) = calculate_chi2(&table).0 {
                if chi2_b2 != 0.0 {
                    best_score = best_score.max(chi2_b2);
                }
            }
            let final_p = chi2_sf(best_score, 1.0);

            let aln_pos = (primary_breakpoint as usize, second_break as usize);
            let (rec, parents) = identify_recombinant(trp, aln_pos);
            raw.push(Event::new_int(
                rec,
                parents,
                primary_breakpoint,
                second_break,
                final_p,
            ));
        }

        raw
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::TripletIdxs;

    const SETTINGS: [(&str, &str); 6] = [
        ("max_pvalue", "1.0"),
        ("win_size", "6"),
        ("strip_gaps", "False"),
        ("fixed_win_size", "True"),
        ("num_var_sites", "5"),
        ("frac_var_sites", "0.1"),
    ];

    fn settings() -> BTreeMap<String, String> {
        SETTINGS
            .iter()
            .map(|(k, v)| (k.to_string(), v.to_string()))
            .collect()
    }

    #[test]
    fn window_positions_and_table() {
        let seq1 = b"ATGCTGACGACGTAGCAGGTAA";
        let seq2 = b"AACCTTGGTGCGAAATGCAAGT";
        let (l1, l2, r1, r2) = MaxChi::get_window_positions(seq1, seq2, 5, 0, 10);
        assert_eq!(l1.as_slice(), b"ATGCT");
        assert_eq!(l2.as_slice(), b"AACCT");
        assert_eq!(r1.as_slice(), b"GACGA");
        assert_eq!(r2.as_slice(), b"TGGTG");

        let table = MaxChi::compute_contingency_table(&r1, &r2, &l1, &l2);
        assert_eq!(table[0], [3.0, 2.0, 5.0]);
        assert_eq!(table[1], [0.0, 5.0, 5.0]);
        assert_eq!(table[2], [3.0, 7.0, 10.0]);
    }

    #[test]
    fn options_from_settings() {
        let mc = MaxChi::from_settings(&settings(), 22);
        assert_eq!(mc.win_size, 6);
        assert!(!mc.strip_gaps);
        assert!(mc.fixed_win_size);
        assert_eq!(mc.num_var_sites, 5);
        assert_eq!(mc.frac_var_sites, 0.1);
    }

    #[test]
    fn execute_produces_events() {
        let seqs = vec![
            b"ATGCTGACGACGTAGCAGGTAA".to_vec(),
            b"AACCTTGGTGCGAAATGCAAGT".to_vec(),
            b"AGCTGACAGCGATGAGCGAATG".to_vec(),
        ];
        let trp = Triplet::new(
            seqs,
            vec!["A".into(), "B".into(), "C".into()],
            TripletIdxs::Single(0, 1, 2),
        );
        let mc = MaxChi::from_settings(&settings(), 22);
        let out = mc.execute(&trp, 100);
        assert!(out.len() <= 3);
        for e in &out {
            assert!(e.start.as_int() <= e.end.as_int());
        }
    }

    /// Tiny deterministic generator so the regression tests need no RNG crate.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 33
        }
        fn nt(&mut self) -> u8 {
            b"ACGT"[(self.next() % 4) as usize]
        }
    }

    /// Recombinant `C` copies `A` before `bp` and `B` after it; `A`/`B` differ
    /// at a fraction of sites, with long invariant stretches in between so the
    /// polymorphic-site alignment is much shorter than the full one.
    fn recombinant_triplet(rng: &mut Lcg, len: usize, bp: usize) -> Triplet {
        let mut a = Vec::with_capacity(len);
        let mut b_ = Vec::with_capacity(len);
        for _ in 0..len {
            let x = rng.nt();
            a.push(x);
            b_.push(if rng.next() % 2 == 0 { rng.nt() } else { x });
        }
        // C also carries a few private mutations; a perfectly clean split gives
        // a degenerate 2x2 table that `calculate_chi2` rejects.
        let c: Vec<u8> = (0..len)
            .map(|i| {
                let parent = if i < bp { a[i] } else { b_[i] };
                if rng.next() % 40 == 0 {
                    rng.nt()
                } else {
                    parent
                }
            })
            .collect();
        Triplet::new(
            vec![a, b_, c],
            vec!["A".into(), "B".into(), "C".into()],
            TripletIdxs::Single(0, 1, 2),
        )
    }

    /// Peaks within half a window of either alignment end used to push the
    /// starting window out of range and panic while slicing.
    #[test]
    fn breakpoints_near_alignment_edges_do_not_panic() {
        let mut settings = settings();
        settings.insert("win_size".into(), "40".into());
        let mut rng = Lcg(42);
        let mut events = 0;
        for trial in 0..300 {
            let len = 80 + (rng.next() % 120) as usize;
            let off = 1 + (rng.next() % 12) as usize;
            let bp = if trial % 2 == 0 { off } else { len - off };
            let trp = recombinant_triplet(&mut rng, len, bp);
            let mc = MaxChi::from_settings(&settings, len);
            for e in mc.execute(&trp, 100) {
                let (s, t) = (e.start.as_int(), e.end.as_int());
                assert!(
                    0 <= s && s <= t && (t as usize) < len,
                    "event {s}..{t} in len {len}"
                );
                events += 1;
            }
        }
        assert!(events > 0, "test never exercised the breakpoint search");
    }

    /// The scan must read windows from the polymorphic-site alignment: the
    /// chi2 peak for a clean single breakpoint should land near it, which it
    /// does not when windows are cut from the full sequences.
    #[test]
    fn scan_uses_polymorphic_sites() {
        let mut settings = settings();
        settings.insert("win_size".into(), "60".into());
        let mut rng = Lcg(7);
        let len = 600;
        let bp = 300;
        let trp = recombinant_triplet(&mut rng, len, bp);
        let mc = MaxChi::from_settings(&settings, len);
        let out = mc.execute(&trp, 100);
        assert_eq!(out.len(), 1, "expected exactly one event, got {out:?}");
        let (s, t) = (out[0].start.as_int() as usize, out[0].end.as_int() as usize);
        assert!(
            s.abs_diff(bp) < 120 || t.abs_diff(bp) < 120,
            "event {s}..{t}, breakpoint {bp}"
        );
    }
}
