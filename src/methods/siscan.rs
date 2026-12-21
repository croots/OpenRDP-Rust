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

/// How the null distribution of pattern counts is obtained.
///
/// SiScan asks whether a window's pattern counts are unusual compared with
/// what you'd get by randomly reassigning each column's four bases to the
/// four sequences ("vertical randomisation").
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum NullModel {
    /// Compute the null mean and variance exactly. A column's outcome under
    /// random reassignment depends only on its own pattern (e.g. "one pair
    /// plus two singletons" lands on each of the 6 pair patterns with
    /// probability 1/6), and columns are independent, so the mean and variance
    /// are sums over columns. Deterministic and far faster than sampling.
    #[default]
    Exact,
    /// Estimate the null from `scan_perm_num` random permutations, replaying
    /// numpy's MT19937 stream so results match the Python reference bit for
    /// bit.
    Permutation,
}

/// The 24 permutations of four rows.
const PERMS4: [[usize; 4]; 24] = {
    let mut out = [[0usize; 4]; 24];
    let mut n = 0;
    let mut a = 0;
    while a < 4 {
        let mut b = 0;
        while b < 4 {
            let mut c = 0;
            while c < 4 {
                if a != b && a != c && b != c {
                    out[n] = [a, b, c, 6 - a - b - c];
                    n += 1;
                }
                c += 1;
            }
            b += 1;
        }
        a += 1;
    }
    out
};

/// Exact null distribution, indexed by a column's observed pattern.
///
/// `pat[p][k]` is how many of the 24 row permutations of a column with
/// pattern `p` produce pattern `k`; `sum[p][j]` is the same for the nine
/// summed categories. Probabilities are these counts divided by 24.
struct NullTable {
    pat: [[u32; 15]; 15],
    sum: [[u32; 9]; 15],
}

fn null_table() -> &'static NullTable {
    static TABLE: std::sync::OnceLock<NullTable> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        let mut pat = [[0u32; 15]; 15];
        let mut seen = [false; 15];
        // One representative column per pattern: enumerate all 4^4 columns.
        for code in 0..256u32 {
            let col = [
                (code & 3) as u8,
                ((code >> 2) & 3) as u8,
                ((code >> 4) & 3) as u8,
                ((code >> 6) & 3) as u8,
            ];
            let p = Siscan::pattern_index(col[0], col[1], col[2], col[3]);
            if seen[p] {
                continue;
            }
            seen[p] = true;
            for perm in PERMS4 {
                let k =
                    Siscan::pattern_index(col[perm[0]], col[perm[1]], col[perm[2]], col[perm[3]]);
                pat[p][k] += 1;
            }
        }
        debug_assert!(seen.iter().all(|&s| s));
        let mut sum = [[0u32; 9]; 15];
        for p in 0..15 {
            let counts: [usize; 15] = pat[p].map(|v| v as usize);
            // The 15 patterns are mutually exclusive, so a summed category's
            // count is still "out of 24".
            sum[p] = Siscan::sum_pattern_counts(&counts).map(|v| v as u32);
        }
        NullTable { pat, sum }
    })
}

/// z-score from an exact null: `(24*obs - M) / sqrt(V)` where `M/24` is the
/// mean and `V/576` the variance. Zero when the null has no variance, matching
/// how the permutation path skips zero-variance categories.
fn exact_z(obs: usize, m: u64, v: u64) -> f64 {
    if v == 0 {
        return 0.0;
    }
    (24.0 * obs as f64 - m as f64) / (v as f64).sqrt()
}

pub struct Siscan {
    pub align: Vec<Seq>,
    pub win_size: usize,
    pub step_size: usize,
    pub strip_gaps: bool,
    pub pvalue_perm_num: usize,
    pub scan_perm_num: usize,
    pub max_pvalues: f64,
    pub null_model: NullModel,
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
            null_model: NullModel::default(),
        }
    }

    /// Select how the null distribution is computed.
    pub fn with_null_model(mut self, null_model: NullModel) -> Self {
        self.null_model = null_model;
        self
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
            null_model: NullModel::default(),
        }
    }

    /// Index (0..15) of the agreement pattern of a single column, using the
    /// same conditions, in the same order, as [`Siscan::count_patterns`].
    /// Equality is transitive, so every column matches exactly one pattern
    /// (the 15 set partitions of four sequences); a unit test checks this
    /// against `count_patterns` for every possible column.
    #[inline]
    pub fn pattern_index(a: u8, b: u8, c: u8, d: u8) -> usize {
        let ab = a == b;
        let bc = b == c;
        let ac = a == c;
        let ad = a == d;
        let cd = c == d;
        let bd = b == d;
        if !ab && !ac && !ad && !bc && !bd && !cd {
            0
        } else if ab && !ac && !ad && !cd {
            1
        } else if ac && !ab && !ad && !bd {
            2
        } else if ad && !ab && !ac && !bc {
            3
        } else if bc && !ab && !bd && !ad {
            4
        } else if bd && !ab && !bc && !ac {
            5
        } else if cd && !bc && !ac && !ab {
            6
        } else if ab && cd && !bc {
            7
        } else if ac && bd && !bc {
            8
        } else if ad && bc && !ab {
            9
        } else if ab && bc && !ad {
            10
        } else if ab && bd && !ac {
            11
        } else if ac && cd && !ab {
            12
        } else if bc && cd && !ab {
            13
        } else {
            14
        }
    }

    /// Exact null z-scores for a window, given its observed pattern counts.
    ///
    /// Because each column's null distribution depends only on its own
    /// pattern, the window's null mean and variance follow from the observed
    /// histogram alone: `mean_k = sum_p n_p * q_pk` and
    /// `var_k = sum_p n_p * q_pk * (1 - q_pk)`, with `q_pk` the probability
    /// that a pattern-`p` column becomes pattern `k`. Integer arithmetic keeps
    /// the zero-variance check exact.
    pub fn exact_z_scores(pat_counts: &[usize; 15]) -> ([f64; 15], [f64; 9]) {
        let t = null_table();
        let mut m_pat = [0u64; 15];
        let mut v_pat = [0u64; 15];
        let mut m_sum = [0u64; 9];
        let mut v_sum = [0u64; 9];
        for (p, &n) in pat_counts.iter().enumerate() {
            if n == 0 {
                continue;
            }
            let n = n as u64;
            for k in 0..15 {
                let c = t.pat[p][k] as u64;
                m_pat[k] += n * c;
                v_pat[k] += n * c * (24 - c);
            }
            for j in 0..9 {
                let c = t.sum[p][j] as u64;
                m_sum[j] += n * c;
                v_sum[j] += n * c * (24 - c);
            }
        }
        let sums = Self::sum_pattern_counts(pat_counts);
        let z_pat = std::array::from_fn(|k| exact_z(pat_counts[k], m_pat[k], v_pat[k]));
        let z_sum = std::array::from_fn(|j| exact_z(sums[j], m_sum[j], v_sum[j]));
        (z_pat, z_sum)
    }

    /// numpy's `permutation(4)` without the allocation: the same Fisher-Yates
    /// steps and the same draws from the generator.
    #[inline]
    fn permutation4(rng: &mut NumpyRng) -> [usize; 4] {
        let mut a = [0usize, 1, 2, 3];
        for i in (1..4).rev() {
            let j = rng.randint(i as u32 + 1) as usize;
            a.swap(i, j);
        }
        a
    }

    /// Pattern counts for one vertically randomised replicate. Equivalent to
    /// building the shuffled 4-row alignment and calling `count_patterns`, but
    /// classifies each permuted column directly instead of materialising it.
    #[inline]
    fn permuted_pattern_counts(seqs: &[&[u8]; 4], rng: &mut NumpyRng) -> [usize; 15] {
        let mut counts = [0usize; 15];
        for col in 0..seqs[0].len() {
            let p = Self::permutation4(rng);
            counts[Self::pattern_index(
                seqs[p[0]][col],
                seqs[p[1]][col],
                seqs[p[2]][col],
                seqs[p[3]][col],
            )] += 1;
        }
        counts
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

        if self.null_model == NullModel::Exact {
            let (z_pat, z_sum) = Self::exact_z_scores(&p);
            return if ps { z_pat[ind] } else { z_sum[ind] };
        }

        let true_val = if ps {
            p[ind] as f64
        } else {
            Self::sum_pattern_counts(&p)[ind] as f64
        };

        let mut null_dist = Vec::with_capacity(self.scan_perm_num);
        for _ in 0..self.scan_perm_num {
            let curr_p = Self::permuted_pattern_counts(seqs, rng);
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
        let raw = Vec::new();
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
            let (z_pat, z_sum) = match self.null_model {
                NullModel::Exact => Self::exact_z_scores(&pat_counts),
                NullModel::Permutation => {
                    self.permutation_z_scores(&seq_array, &pat_counts, &mut np)
                }
            };

            z_pattern_values[mid] = std::array::from_fn(|i| Some(z_pat[i]));
            z_sum_values[mid] = z_sum.map(Some);

            window += self.step_size;
        }
        self.finish(
            trp,
            nodes,
            root,
            selected,
            z_pattern_values,
            z_sum_values,
            &mut np,
            raw,
        )
    }

    /// Monte Carlo null for one window: `scan_perm_num` vertically randomised
    /// replicates, population mean and SD, as in the Python reference.
    fn permutation_z_scores(
        &self,
        seq_array: &[&[u8]; 4],
        pat_counts: &[usize; 15],
        np: &mut NumpyRng,
    ) -> ([f64; 15], [f64; 9]) {
        let sum_pat_counts = Self::sum_pattern_counts(pat_counts);
        let mut p_counts = vec![[0usize; 15]; self.scan_perm_num];
        let mut sum_p_counts = vec![[0usize; 9]; self.scan_perm_num];
        for rep in 0..self.scan_perm_num {
            let curr_p = Self::permuted_pattern_counts(seq_array, np);
            p_counts[rep] = curr_p;
            sum_p_counts[rep] = Self::sum_pattern_counts(&curr_p);
        }
        {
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
            (z_pat, z_sum)
        }
    }

    /// Signal detection, breakpoint refinement and p-values, given the
    /// per-window z-scores.
    #[allow(clippy::too_many_arguments)]
    fn finish(
        &self,
        trp: &mut Triplet,
        nodes: &[Node],
        root: usize,
        selected: usize,
        z_pattern_values: Vec<[Option<f64>; 14]>,
        z_sum_values: Vec<[Option<f64>; 9]>,
        np: &mut NumpyRng,
        mut raw: Vec<Event>,
    ) -> Vec<Event> {
        let seq_len = trp.sequences[0].len();
        let align_len = self.align[0].len();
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
                let p_val = stats::norm_sf(self.shuffle(&seqs, lr, np));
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
            .with_null_model(NullModel::Permutation)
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

    const NT: [u8; 4] = [b'A', b'C', b'G', b'T'];

    #[test]
    fn pattern_index_matches_count_patterns() {
        for &a in &NT {
            for &b_ in &NT {
                for &c in &NT {
                    for &d in &NT {
                        let cols: [&[u8]; 4] = [&[a], &[b_], &[c], &[d]];
                        let counts = Siscan::count_patterns(&cols);
                        let expected = counts.iter().position(|&n| n == 1).unwrap();
                        assert_eq!(counts.iter().sum::<usize>(), 1);
                        assert_eq!(Siscan::pattern_index(a, b_, c, d), expected);
                    }
                }
            }
        }
    }

    /// The allocation-free replicate must consume the RNG identically and
    /// produce the same counts as the original build-then-count code.
    #[test]
    fn permuted_counts_match_materialised() {
        let (r1, r2, r3, d) = pattern_rows();
        let seqs: [&[u8]; 4] = [&r1, &r2, &r3, &d];
        let l = r1.len();
        let mut fast = NumpyRng::new(7);
        let mut slow = NumpyRng::new(7);
        for _ in 0..200 {
            let got = Siscan::permuted_pattern_counts(&seqs, &mut fast);
            let mut a1 = vec![vec![0u8; l]; 4];
            for c in 0..l {
                let perm = slow.permutation(4);
                for r in 0..4 {
                    a1[r][c] = seqs[perm[r]][c];
                }
            }
            let refs: [&[u8]; 4] = [&a1[0], &a1[1], &a1[2], &a1[3]];
            assert_eq!(got, Siscan::count_patterns(&refs));
        }
    }

    /// Every column type is spread over its patterns exactly as a uniformly
    /// random row order would spread it.
    #[test]
    fn null_table_rows_are_distributions() {
        let t = null_table();
        for p in 0..15 {
            assert_eq!(t.pat[p].iter().sum::<u32>(), 24);
        }
        assert_eq!(t.pat[14][14], 24);
        assert_eq!(t.pat[0][0], 24);
        for p in 1..7 {
            assert!((1..7).all(|q| t.pat[p][q] == 4));
        }
        for p in 7..10 {
            assert!((7..10).all(|q| t.pat[p][q] == 8));
        }
        for p in 10..14 {
            assert!((10..14).all(|q| t.pat[p][q] == 6));
        }
    }

    /// With many permutations the Monte Carlo null converges to the exact one.
    #[test]
    fn exact_null_matches_monte_carlo_limit() {
        let (r1, r2, r3, d) = pattern_rows();
        let seqs: [&[u8]; 4] = [&r1, &r2, &r3, &d];
        let obs = Siscan::count_patterns(&seqs);
        let obs_sum = Siscan::sum_pattern_counts(&obs);
        let (z_pat, z_sum) = Siscan::exact_z_scores(&obs);

        let n = 50_000usize;
        let mut rng = NumpyRng::new(11);
        let mut s1 = [0f64; 24];
        let mut s2 = [0f64; 24];
        for _ in 0..n {
            let c = Siscan::permuted_pattern_counts(&seqs, &mut rng);
            let s = Siscan::sum_pattern_counts(&c);
            for k in 0..15 {
                s1[k] += c[k] as f64;
                s2[k] += (c[k] * c[k]) as f64;
            }
            for k in 0..9 {
                s1[15 + k] += s[k] as f64;
                s2[15 + k] += (s[k] * s[k]) as f64;
            }
        }
        for k in 0..24 {
            let mean = s1[k] / n as f64;
            let var = s2[k] / n as f64 - mean * mean;
            let (o, exact) = if k < 15 {
                (obs[k] as f64, z_pat[k])
            } else {
                (obs_sum[k - 15] as f64, z_sum[k - 15])
            };
            if var < 1e-9 {
                assert_eq!(exact, 0.0, "slot {k}: degenerate null must give z = 0");
                continue;
            }
            let mc = (o - mean) / var.sqrt();
            assert!(
                (mc - exact).abs() < 0.05,
                "slot {k}: mc {mc} vs exact {exact}"
            );
        }
    }

    #[test]
    fn exact_shuffle_ignores_rng() {
        let (r1, r2, r3, d) = pattern_rows();
        let siscan = Siscan::new(
            vec![r1.clone(), r2.clone(), r3.clone()],
            1,
            20,
            true,
            100,
            10,
            0.05,
        );
        assert_eq!(siscan.null_model, NullModel::Exact);
        let seqs: [&[u8]; 4] = [&r1, &r2, &r3, &d];
        let z1 = siscan.shuffle(&seqs, (true, 1), &mut NumpyRng::new(1));
        let z2 = siscan.shuffle(&seqs, (true, 1), &mut NumpyRng::new(999));
        assert_eq!(z1, z2);
        assert!(z1.is_finite());
    }
}
