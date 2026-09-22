//! The SiScan detection method.

use std::collections::BTreeMap;

use crate::common::{find_parent, Event, Node, Seq, Triplet};
use crate::config::{get_bool_str, get_float, get_int};
use crate::rng::{NumpyRng, PyRng};
use crate::stats;

/// Four z-values (patterns/sums) for a single aligned position.
pub type Z4 = [Option<f64>; 4];
/// A series of z-values over all positions.
pub type ZSeries = Vec<Z4>;
/// An interval: (start, end, signal, pattern/sum identifier).
pub type Interval = (usize, usize, usize, (bool, usize));

pub struct Siscan {
    pub align: Vec<Seq>,
    pub win_size: usize,
    pub step_size: usize,
    pub strip_gaps: bool,
    pub pvalue_perm_num: usize,
    pub scan_perm_num: usize,
    pub max_pvalues: f64,
}

impl Siscan {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        align: Vec<Seq>,
        win_size: usize,
        step_size: usize,
        strip_gaps: bool,
        pvalue_perm_num: usize,
        scan_perm_num: usize,
        max_pvalues: f64,
    ) -> Self {
        Siscan {
            align,
            win_size,
            step_size,
            strip_gaps,
            pvalue_perm_num,
            scan_perm_num,
            max_pvalues,
        }
    }

    pub fn from_settings(settings: &BTreeMap<String, String>, align: Vec<Seq>) -> Self {
        let n_cols = align.first().map(|s| s.len()).unwrap_or(0);
        let mut win_size = get_int(settings, "win_size", 30).unsigned_abs() as usize;
        let mut step_size = get_int(settings, "step_size", 20).unsigned_abs() as usize;
        let strip_gaps = get_bool_str(settings, "strip_gaps", "True", true);
        let mut pvalue_perm_num = get_int(settings, "pvalue_perm_num", 100).max(0) as usize;
        let mut scan_perm_num = get_int(settings, "scan_perm_num", 100).max(0) as usize;
        let max_pvalues = get_float(settings, "max_pvalue", 0.05).abs();

        if win_size > n_cols {
            win_size = 200;
        }
        if step_size >= win_size || step_size > n_cols {
            step_size = 20;
        }
        if pvalue_perm_num == 0 {
            pvalue_perm_num = 1000;
        }
        if scan_perm_num == 0 {
            scan_perm_num = 100;
        }

        Siscan {
            align,
            win_size,
            step_size,
            strip_gaps,
            pvalue_perm_num,
            scan_perm_num,
            max_pvalues,
        }
    }

    /// Count the 15 possible patterns across a 4-sequence column alignment.
    pub fn count_patterns(seqs: &[&[u8]]) -> [usize; 15] {
        let l = seqs[0].len();
        let mut p = [0usize; 15];
        for i in 0..l {
            let (a, b, c, d) = (seqs[0][i], seqs[1][i], seqs[2][i], seqs[3][i]);
            let ab = a == b;
            let bc = b == c;
            let ac = a == c;
            let ad = a == d;
            let cd = c == d;
            let bd = b == d;

            if !ab && !ac && !ad && !bc && !bd && !cd {
                p[0] += 1;
            }
            if ab && !ac && !ad && !cd {
                p[1] += 1;
            }
            if ac && !ab && !ad && !bd {
                p[2] += 1;
            }
            if ad && !ab && !ac && !bc {
                p[3] += 1;
            }
            if bc && !ab && !bd && !ad {
                p[4] += 1;
            }
            if bd && !ab && !bc && !ac {
                p[5] += 1;
            }
            if cd && !bc && !ac && !ab {
                p[6] += 1;
            }
            if ab && cd && !bc {
                p[7] += 1;
            }
            if ac && bd && !bc {
                p[8] += 1;
            }
            if ad && bc && !ab {
                p[9] += 1;
            }
            if ab && bc && !ad {
                p[10] += 1;
            }
            if ab && bd && !ac {
                p[11] += 1;
            }
            if ac && cd && !ab {
                p[12] += 1;
            }
            if bc && cd && !ab {
                p[13] += 1;
            }
            if ab && bc && ad {
                p[14] += 1;
            }
        }
        p
    }

    /// Sum pattern counts where two sequences are identical.
    pub fn sum_pattern_counts(p: &[usize; 15]) -> [usize; 9] {
        let mut s = [0usize; 9];
        s[0] = p[1] + p[6] + p[7];
        s[1] = p[2] + p[5] + p[8];
        s[2] = p[3] + p[4] + p[9];
        s[3] = p[1] + p[7] + p[10] + p[11];
        s[4] = p[2] + p[8] + p[10] + p[12];
        s[5] = p[3] + p[9] + p[11] + p[12];
        s[6] = p[4] + p[9] + p[10] + p[13];
        s[7] = p[5] + p[8] + p[11] + p[13];
        s[8] = p[6] + p[7] + p[12] + p[13];
        s
    }

    pub fn find_interval(&self, ind: usize, maj: &[Z4], close: &[Z4], ps: usize) -> (usize, usize) {
        let z_cut = stats::norm_ppf(1.0 - (0.05 / (close.len() / self.win_size) as f64));
        let mut end = ind;
        loop {
            if end >= maj.len() {
                break;
            }
            match (maj[end][ps], close[end][ps]) {
                (Some(m), Some(c)) => {
                    if m > c && m > z_cut {
                        end += 1;
                    } else {
                        break;
                    }
                }
                _ => break,
            }
        }
        (ind, end.saturating_sub(1))
    }

    pub fn get_ps(signal: usize, ind: usize, lr: usize) -> (bool, usize) {
        let seq_1_2 = [(true, 2), (true, 7), (false, 0), (false, 3)];
        let seq_1_3 = [(true, 2), (true, 8), (false, 4), (false, 5)];
        let seq_2_3 = [(true, 4), (true, 9), (false, 2), (false, 6)];
        let signal_orders = [(seq_1_2, seq_1_3), (seq_2_3, seq_1_2), (seq_1_3, seq_2_3)];
        let pair = if ind == 0 {
            signal_orders[signal].0
        } else {
            signal_orders[signal].1
        };
        pair[lr]
    }

    pub fn find_signal(
        &self,
        close: &ZSeries,
        maj1: &ZSeries,
        maj2: &ZSeries,
        signal: usize,
    ) -> (Vec<Interval>, Vec<Interval>) {
        let z_cut = stats::norm_ppf(1.0 - (0.05 / (self.align[0].len() / self.step_size) as f64));
        let mut m1_intervals = Vec::new();
        let mut m2_intervals = Vec::new();

        for ps in 0..4 {
            let mut ind = 0usize;
            while ind < close.len() {
                if let (Some(v), Some(c)) = (maj1[ind][ps], close[ind][ps]) {
                    if v != 0.0 && v > c && v > z_cut {
                        let (i, new) = self.find_interval(ind, maj1, close, ps);
                        let ps_fin = Self::get_ps(signal, 0, ps);
                        m1_intervals.push((i, new, signal, ps_fin));
                        ind = new;
                    }
                }
                ind += 1;
            }

            let mut ind2 = 0usize;
            while ind2 < close.len() {
                if let (Some(v), Some(c)) = (maj2[ind2][ps], close[ind2][ps]) {
                    if v != 0.0 && v > c && v > z_cut {
                        let (i, new) = self.find_interval(ind2, maj2, close, ps);
                        let ps_fin = Self::get_ps(signal, 1, ps);
                        m2_intervals.push((i, new, signal, ps_fin));
                        ind2 = new;
                    }
                }
                ind2 += 1;
            }
        }
        (m1_intervals, m2_intervals)
    }

    pub fn adjust_nt_f(eq1: &[u8], eq2: &[u8], diff: &[u8], start: usize, end: usize) -> usize {
        let mut start = start;
        while start < end {
            if eq1[start] == eq2[start] && eq1[start] != diff[start] {
                return start;
            }
            start += 1;
        }
        start
    }

    pub fn adjust_nt_r(eq1: &[u8], eq2: &[u8], diff: &[u8], start: usize, end: usize) -> usize {
        let mut start = start;
        while start > end {
            if eq1[start] == eq2[start] && eq1[start] != diff[start] {
                return start;
            }
            start -= 1;
        }
        start
    }

    /// Regenerate a null distribution and return the z-score for a pattern/sum.
    pub fn shuffle(&self, seqs: &[&[u8]; 4], ps_ind: (bool, usize), rng: &mut NumpyRng) -> f64 {
        let ps = ps_ind.0;
        let ind = ps_ind.1;

        let p = Self::count_patterns(seqs);
        let true_val = if ps {
            p[ind] as f64
        } else {
            Self::sum_pattern_counts(&p)[ind] as f64
        };

        let mut null_dist = Vec::with_capacity(self.scan_perm_num);
        let l = seqs[0].len();
        for _ in 0..self.scan_perm_num {
            let mut a1 = vec![vec![0u8; l]; 4];
            for c in 0..l {
                let perm = rng.permutation(4);
                for r in 0..4 {
                    a1[r][c] = seqs[perm[r]][c];
                }
            }
            let refs: [&[u8]; 4] = [&a1[0], &a1[1], &a1[2], &a1[3]];
            let curr_p = Self::count_patterns(&refs);
            if ps {
                null_dist.push(curr_p[ind] as f64);
            } else {
                null_dist.push(Self::sum_pattern_counts(&curr_p)[ind] as f64);
            }
        }

        let n = null_dist.len() as f64;
        let mean = null_dist.iter().sum::<f64>() / n;
        let var = null_dist.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n;
        let sd = var.sqrt();
        (true_val - mean) / sd
    }

    /// Execute SiScan for a single triplet.
    pub fn execute(&self, trp: &mut Triplet, nodes: &[Node], root: usize, seed: i64) -> Vec<Event> {
        let mut raw = Vec::new();
        let mut py = PyRng::new(seed);
        let mut np = NumpyRng::new(seed as u32);

        let seq_len = trp.sequences[0].len();
        let align_len = self.align[0].len();
        let mut z_pattern_values: Vec<[Option<f64>; 14]> = vec![[None; 14]; seq_len];
        let mut z_sum_values: Vec<[Option<f64>; 9]> = vec![[None; 9]; seq_len];

        let selected = py.choice_index(3);
        np.shuffle(&mut trp.sequences[selected]);

        let mut window = 0usize;
        while window < align_len {
            let win_end = window + self.win_size;
            let mid = (window + win_end) / 2;
            if mid >= z_pattern_values.len() {
                window += self.step_size;
                continue;
            }
            let end = win_end.min(align_len);
            let a = &trp.sequences[0][window..end];
            let b = &trp.sequences[1][window..end];
            let c = &trp.sequences[2][window..end];
            let d = &trp.sequences[selected][window..end];
            let seq_array: [&[u8]; 4] = [a, b, c, d];

            let pat_counts = Self::count_patterns(&seq_array);
            let sum_pat_counts = Self::sum_pattern_counts(&pat_counts);

            let l = seq_array[0].len();
            let mut p_counts = vec![[0usize; 15]; self.scan_perm_num];
            let mut sum_p_counts = vec![[0usize; 9]; self.scan_perm_num];
            for rep in 0..self.scan_perm_num {
                let mut a1 = vec![vec![0u8; l]; 4];
                for col in 0..l {
                    let perm = np.permutation(4);
                    for r in 0..4 {
                        a1[r][col] = seq_array[perm[r]][col];
                    }
                }
                let refs: [&[u8]; 4] = [&a1[0], &a1[1], &a1[2], &a1[3]];
                let curr_p = Self::count_patterns(&refs);
                p_counts[rep] = curr_p;
                sum_p_counts[rep] = Self::sum_pattern_counts(&curr_p);
            }

            let mut z_pat = [0.0f64; 15];
            for num in 0..15 {
                let mean =
                    p_counts.iter().map(|r| r[num] as f64).sum::<f64>() / self.scan_perm_num as f64;
                let var = p_counts
                    .iter()
                    .map(|r| (r[num] as f64 - mean).powi(2))
                    .sum::<f64>()
                    / self.scan_perm_num as f64;
                if var == 0.0 {
                    continue;
                }
                z_pat[num] = (pat_counts[num] as f64 - mean) / var.sqrt();
            }

            let mut z_sum = [0.0f64; 9];
            for num in 0..9 {
                let mean = sum_p_counts.iter().map(|r| r[num] as f64).sum::<f64>()
                    / self.scan_perm_num as f64;
                let var = sum_p_counts
                    .iter()
                    .map(|r| (r[num] as f64 - mean).powi(2))
                    .sum::<f64>()
                    / self.scan_perm_num as f64;
                if var == 0.0 {
                    continue;
                }
                z_sum[num] = (sum_pat_counts[num] as f64 - mean) / var.sqrt();
            }

            z_pattern_values[mid] = std::array::from_fn(|i| Some(z_pat[i]));
            z_sum_values[mid] = z_sum.map(Some);

            window += self.step_size;
        }

        let mut seq_1_2: ZSeries = Vec::with_capacity(seq_len);
        let mut seq_1_3: ZSeries = Vec::with_capacity(seq_len);
        let mut seq_2_3: ZSeries = Vec::with_capacity(seq_len);
        for i in 0..seq_len {
            let zp = &z_pattern_values[i];
            let zs = &z_sum_values[i];
            seq_1_2.push([zp[2], zp[7], zs[0], zs[3]]);
            seq_1_3.push([zp[2], zp[8], zs[4], zs[5]]);
            seq_2_3.push([zp[4], zp[9], zs[2], zs[6]]);
        }

        let (s1, s2, s3) = (
            trp.names[0].clone(),
            trp.names[1].clone(),
            trp.names[2].clone(),
        );
        let names = [s1.as_str(), s2.as_str(), s3.as_str()];
        let (parent1, parent2) = find_parent(nodes, root, &s1, &s2, &s3);
        let recombinant = names
            .iter()
            .find(|n| **n != parent1 && **n != parent2)
            .map(|s| s.to_string())
            .unwrap_or_else(|| s1.clone());
        let signal = names.iter().position(|n| **n == recombinant).unwrap_or(0);

        let signal_orders = [
            (&seq_2_3, &seq_1_2, &seq_1_3),
            (&seq_1_3, &seq_2_3, &seq_1_2),
            (&seq_1_2, &seq_1_3, &seq_2_3),
        ];
        let (x, y, z) = signal_orders[signal];
        let (min1, min2) = self.find_signal(x, y, z, signal);

        let n_windows = align_len.div_ceil(self.step_size);
        let threshold = 0.05 / n_windows as f64;

        for signals in [min1, min2] {
            for (start, end, sig, lr) in signals {
                let sequence_orders = [
                    (&trp.sequences[1], &trp.sequences[2], &trp.sequences[0]),
                    (&trp.sequences[0], &trp.sequences[2], &trp.sequences[1]),
                    (&trp.sequences[0], &trp.sequences[1], &trp.sequences[2]),
                ];
                let (xx, yy, zz) = sequence_orders[sig];
                let start = Self::adjust_nt_f(xx, yy, zz, start, end);
                let end = Self::adjust_nt_r(xx, yy, zz, end, start);
                if end == start {
                    continue;
                }
                let out = &trp.sequences[selected];
                let seqs: [&[u8]; 4] = [xx, yy, zz, out];
                let p_val = stats::norm_sf(self.shuffle(&seqs, lr, &mut np));
                if p_val < threshold {
                    raw.push(Event {
                        recombinant: recombinant.clone(),
                        parents: vec![parent1.clone(), parent2.clone()],
                        start: crate::common::PyVal::Int(start as i64),
                        end: crate::common::PyVal::Int(end as i64),
                        pvalue: crate::common::PyVal::Float(p_val),
                    });
                }
            }
        }

        raw
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn b(chars: &[u8]) -> Vec<u8> {
        chars.to_vec()
    }

    fn pattern_rows() -> (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>) {
        let r1 = b(&[
            b'A', b'G', b'C', b'T', b'A', b'C', b'T', b'G', b'A', b'C', b'A', b'C', b'T', b'G',
            b'C', b'A', b'T', b'G', b'A', b'C', b'G', b'T', b'A', b'C', b'G', b'T', b'A', b'C',
            b'G', b'T',
        ]);
        let r2 = b(&[
            b'C', b'A', b'C', b'T', b'T', b'G', b'G', b'T', b'A', b'C', b'C', b'T', b'A', b'C',
            b'C', b'T', b'G', b'A', b'G', b'T', b'G', b'T', b'A', b'C', b'C', b'A', b'T', b'G',
            b'G', b'T',
        ]);
        let r3 = b(&[
            b'G', b'T', b'G', b'A', b'A', b'G', b'G', b'A', b'A', b'C', b'G', b'T', b'T', b'G',
            b'G', b'C', b'T', b'G', b'T', b'G', b'G', b'T', b'G', b'T', b'G', b'T', b'G', b'G',
            b'G', b'T',
        ]);
        let d = b(&[
            b'T', b'C', b'T', b'G', b'C', b'A', b'A', b'G', b'C', b'T', b'A', b'C', b'T', b'G',
            b'G', b'C', b'G', b'C', b'A', b'C', b'A', b'C', b'A', b'C', b'G', b'T', b'T', b'G',
            b'G', b'T',
        ]);
        (r1, r2, r3, d)
    }

    fn pattern_siscan() -> Siscan {
        let (r1, r2, r3, _) = pattern_rows();
        Siscan::new(vec![r1, r2, r3], 1, 20, true, 100, 10, 0.05)
    }

    #[test]
    fn sum_pattern_matches_python() {
        let counts = [2usize; 15];
        assert_eq!(
            Siscan::sum_pattern_counts(&counts),
            [6, 6, 6, 8, 8, 8, 8, 8, 8]
        );
    }

    #[test]
    fn adjust_nt_matches_python() {
        let a = b(&[b'A', b'A', b'A', b'C', b'C', b'C', b'T', b'T']);
        let bb = b(&[b'C', b'C', b'C', b'C', b'A', b'A', b'T', b'T']);
        let diff = b(&[b'C', b'C', b'C', b'A', b'A', b'A', b'T', b'T']);
        assert_eq!(Siscan::adjust_nt_f(&a, &bb, &diff, 0, 7), 3);
        assert_eq!(Siscan::adjust_nt_r(&a, &bb, &diff, 7, 0), 3);
    }

    #[test]
    fn get_ps_matches_python() {
        assert_eq!(Siscan::get_ps(0, 0, 2), (false, 0));
    }

    #[test]
    fn shuffle_matches_python() {
        let siscan = pattern_siscan();
        let (r1, r2, r3, d) = pattern_rows();
        let seqs: [&[u8]; 4] = [&r1, &r2, &r3, &d];

        let mut rng = NumpyRng::new(1);
        let z = siscan.shuffle(&seqs, (true, 1), &mut rng);
        assert!((z - (-0.06917)).abs() < 1e-4, "got {z}");

        let mut rng = NumpyRng::new(1);
        let z = siscan.shuffle(&seqs, (false, 2), &mut rng);
        assert!((z - 1.90516).abs() < 1e-4, "got {z}");
    }

    #[test]
    fn count_patterns_matches_python() {
        let (r1, r2, r3, d) = pattern_rows();
        let seqs: [&[u8]; 4] = [&r1, &r2, &r3, &d];
        let counts = Siscan::count_patterns(&seqs);
        assert_eq!(counts, [2, 2, 2, 4, 2, 1, 1, 1, 1, 1, 4, 2, 4, 1, 2]);
    }

    #[test]
    fn find_interval_matches_python() {
        let siscan = pattern_siscan();
        let mut maj: ZSeries = Vec::new();
        let mut close: ZSeries = Vec::new();
        for i in 0..10 {
            let mut m = [Some(100.0); 4];
            if i == 8 {
                m[1] = Some(0.0);
            }
            maj.push(m);
            close.push([Some(1.0); 4]);
        }
        assert_eq!(siscan.find_interval(1, &maj, &close, 1), (1, 7));
    }

    #[test]
    fn find_signal_matches_python() {
        let (r1, r2, r3, _) = pattern_rows();
        let siscan = Siscan::new(vec![r1, r2, r3], 1, 20, true, 100, 10, 0.05);
        let close: ZSeries = (0..10).map(|_| [Some(5.0); 4]).collect();
        let maj1: ZSeries = (0..10)
            .map(|i| {
                let v = if i < 3 { 1.0 } else { 7.0 };
                [Some(v); 4]
            })
            .collect();
        let maj2: ZSeries = (0..10)
            .map(|i| {
                let v = if i == 0 || i == 9 { 1.0 } else { 7.0 };
                [Some(v); 4]
            })
            .collect();
        let (m1, m2) = siscan.find_signal(&close, &maj1, &maj2, 2);
        let expected1 = vec![
            (3, 9, 2, (true, 2)),
            (3, 9, 2, (true, 8)),
            (3, 9, 2, (false, 4)),
            (3, 9, 2, (false, 5)),
        ];
        let expected2 = vec![
            (1, 8, 2, (true, 4)),
            (1, 8, 2, (true, 9)),
            (1, 8, 2, (false, 2)),
            (1, 8, 2, (false, 6)),
        ];
        assert_eq!(m1, expected1);
        assert_eq!(m2, expected2);
    }
}
