//! The Bootscan (RECSCAN) detection method.

use std::collections::BTreeMap;

use half::f16;
use rayon::prelude::*;

use crate::common::{jc_distance, Event, PyVal, Seq, Triplet, TripletIdxs};
use crate::config::{get_float, get_int};
use crate::rng::NumpyRng;

/// Bootstrap distances for every scan window and replicate.
///
/// Stored per distance (`[distance][window][replicate]`), so a triplet reads
/// three contiguous series instead of touching every window's full distance
/// matrix. With all pairs that would be O(n²) work per triplet.
pub struct BootscanMatrices {
    nwin: usize,
    reps: usize,
    data: Vec<f16>,
}

impl BootscanMatrices {
    /// All `nwin * reps` values of distance `d`, window-major.
    fn series(&self, d: usize) -> &[f16] {
        let len = self.nwin * self.reps;
        &self.data[d * len..(d + 1) * len]
    }
}

/// Windows computed per batch while building the matrices. This bounds the
/// temporary memory used before values are moved into the per-distance layout.
const WINDOW_BATCH: usize = 64;

pub struct Bootscan {
    pub win_size: usize,
    pub step_size: usize,
    pub num_replicates: usize,
    pub random_seed: u32,
    pub cutoff: f64,
    pub max_pvalue: f64,
    pub use_distances: bool,
    pub align: Vec<Seq>,
    pub ref_align: Option<Vec<Seq>>,
}

impl Bootscan {
    pub fn from_settings(
        settings: &BTreeMap<String, String>,
        align: Vec<Seq>,
        ref_align: Option<Vec<Seq>>,
    ) -> Self {
        let n_cols = align.first().map(|s| s.len()).unwrap_or(0);
        let mut win_size = get_int(settings, "win_size", 200).unsigned_abs() as usize;
        let mut step_size = get_int(settings, "step_size", 20).unsigned_abs() as usize;
        let mut num_replicates = get_int(settings, "num_replicates", 100).unsigned_abs() as usize;
        let mut random_seed = get_int(settings, "random_seed", 3);
        let max_pvalue = get_float(settings, "max_pvalue", 0.05).abs();
        let mut cutoff = get_float(settings, "cutoff_percentage", 0.7);
        let use_distances = settings
            .get("scan")
            .map(|s| s == "distances")
            .unwrap_or(true);

        if win_size > n_cols {
            win_size = 200;
        }
        if step_size >= win_size {
            step_size = 20;
        }
        if num_replicates == 0 {
            num_replicates = 100;
        }
        if random_seed < 0 {
            random_seed = 3;
        }
        if cutoff <= 0.0 || cutoff > 1.0 {
            cutoff = 0.7;
        }

        Bootscan {
            win_size,
            step_size,
            num_replicates,
            random_seed: random_seed as u32,
            cutoff,
            max_pvalue,
            use_distances,
            align,
            ref_align,
        }
    }

    /// Number of pairwise distances stored per replicate.
    fn distance_count(&self) -> usize {
        match &self.ref_align {
            Some(r) => self.align.len() * r.len(),
            None => self.align.len() * self.align.len().saturating_sub(1) / 2,
        }
    }

    /// Scan a single window, returning `num_replicates` distance vectors.
    pub fn scan(&self, i: usize) -> Vec<Vec<f16>> {
        let n = self.align.len();
        let width = self.win_size.min(self.align[0].len().saturating_sub(i));
        let mut rng = NumpyRng::new(self.random_seed);
        let mut out = Vec::with_capacity(self.num_replicates);

        for _ in 0..self.num_replicates {
            let idx: Vec<usize> = (0..width)
                .map(|_| rng.randint(width as u32) as usize)
                .collect();

            let rep: Vec<Vec<u8>> = self
                .align
                .iter()
                .map(|s| idx.iter().map(|&c| s[i + c]).collect())
                .collect();

            let mut dists = Vec::with_capacity(self.distance_count());
            if let Some(rref) = &self.ref_align {
                let ref_rep: Vec<Vec<u8>> = rref
                    .iter()
                    .map(|s| idx.iter().map(|&c| s[i + c]).collect())
                    .collect();
                for q in &rep {
                    for r in &ref_rep {
                        dists.push(f16::from_f64(jc_distance(q, r)));
                    }
                }
            } else {
                for a in 0..n {
                    for b in (a + 1)..n {
                        dists.push(f16::from_f64(jc_distance(&rep[a], &rep[b])));
                    }
                }
            }
            out.push(dists);
        }
        out
    }

    /// Build all distance matrices needed by `execute`.
    ///
    /// Windows are independent (each reseeds the RNG), so they are computed in
    /// parallel. The result is identical to computing them in order.
    pub fn scanning_phase(&self) -> BootscanMatrices {
        let align_len = self.align[0].len();
        let nwin = align_len / self.step_size;
        let reps = self.num_replicates;
        let block = nwin * reps;
        let mut data = vec![f16::ZERO; self.distance_count() * block];
        if block > 0 && !data.is_empty() {
            for start in (0..nwin).step_by(WINDOW_BATCH) {
                let end = (start + WINDOW_BATCH).min(nwin);
                let wins: Vec<Vec<Vec<f16>>> = (start..end)
                    .into_par_iter()
                    .map(|w| self.scan(w * self.step_size))
                    .collect();
                data.par_chunks_mut(block)
                    .enumerate()
                    .for_each(|(d, series)| {
                        for (k, win) in wins.iter().enumerate() {
                            let base = (start + k) * reps;
                            for (r, dists) in win.iter().enumerate() {
                                series[base + r] = dists[d];
                            }
                        }
                    });
            }
        }
        BootscanMatrices { nwin, reps, data }
    }

    fn argmin(vals: &[f64]) -> usize {
        let mut best = 0usize;
        for (i, v) in vals.iter().enumerate() {
            if *v < vals[best] {
                best = i;
            }
        }
        best
    }

    /// Execute Bootscan for a single triplet.
    pub fn execute(&self, idxs: TripletIdxs, trp: &Triplet, mats: &BootscanMatrices) -> Vec<Event> {
        let mut raw = Vec::new();
        let n = self.align.len();
        let nwin = mats.nwin;
        let reps = mats.reps;
        let is_ref = self.ref_align.is_some();

        // Distance indices of the triplet's pairs: (a,b), then (b,c) or unused
        // for reference scans, then (a,c).
        let pair = |a: usize, b: usize| a * (n - 1) - a * (a.wrapping_sub(1)) / 2 + b - a - 1;
        let (d_ab, d_bc, d_ac) = match idxs {
            TripletIdxs::Ref { query, ref1, ref2 } => {
                let nr = self.ref_align.as_ref().unwrap().len();
                (query * nr + ref1, None, query * nr + ref2)
            }
            TripletIdxs::Single(i0, i1, i2) => (pair(i0, i1), Some(pair(i1, i2)), pair(i0, i2)),
        };
        let s_ab = mats.series(d_ab);
        let s_bc = d_bc.map(|d| mats.series(d));
        let s_ac = mats.series(d_ac);

        let mut ab_support = vec![0.0f64; nwin];
        let mut bc_support = vec![0.0f64; nwin];
        let mut ac_support = vec![0.0f64; nwin];

        let denom = self.num_replicates as f64;
        for w in 0..nwin {
            // How often each pair is the closest across the replicates.
            let mut counts = [0usize; 3];
            for i in w * reps..(w + 1) * reps {
                let ab = s_ab[i].to_f64();
                let ac = s_ac[i].to_f64();
                match s_bc {
                    None => counts[Self::argmin(&[ab, ac])] += 1,
                    Some(bc) => counts[Self::argmin(&[ab, bc[i].to_f64(), ac])] += 1,
                }
            }
            ab_support[w] = counts[0] as f64 / denom;
            if is_ref {
                ac_support[w] = counts[1] as f64 / denom;
            } else {
                bc_support[w] = counts[1] as f64 / denom;
                ac_support[w] = counts[2] as f64 / denom;
            }
        }

        let supports: Vec<Vec<f64>> = if is_ref {
            vec![ab_support, ac_support]
        } else {
            vec![ab_support, bc_support, ac_support]
        };
        let n_support_rows = supports.len();

        let supports_max: Vec<usize> = (0..nwin)
            .map(|w| {
                let mut best = 0usize;
                for r in 1..n_support_rows {
                    if supports[r][w] > supports[best][w] {
                        best = r;
                    }
                }
                best
            })
            .collect();
        let supports_thresh: Vec<Vec<bool>> = supports
            .iter()
            .map(|row| row.iter().map(|v| *v > self.cutoff).collect())
            .collect();

        // Transition window locations.
        let mut transitions: Vec<usize> = Vec::new();
        if nwin > self.step_size {
            for w in 1..(nwin - self.step_size) {
                if (0..n_support_rows).any(|r| supports_thresh[r][w]) {
                    // np.argmax on a boolean array returns the first True.
                    let max1 = (0..n_support_rows)
                        .find(|&r| supports_thresh[r][w])
                        .unwrap();
                    if !supports_thresh[max1][w + 1] {
                        for j in 1..self.step_size {
                            if w + j >= nwin {
                                break;
                            }
                            let max2 = supports_max[w + j];
                            if max2 != max1 && supports_thresh[max2][w + j] {
                                transitions.push(w);
                                transitions.push(w + j);
                                break;
                            }
                        }
                    }
                }
            }
        }

        let mut locations = vec![0usize];
        locations.extend(transitions);
        locations.push(nwin.saturating_sub(1));

        let groupings: Vec<(usize, usize)> = if is_ref {
            vec![(0, 2), (0, 1)]
        } else {
            vec![(0, 2), (0, 1), (1, 2)]
        };
        let trps = [0usize, 1, 2];
        let mut possible_regions: Vec<(usize, (usize, usize))> = Vec::new();
        for (rec_pot, grouping) in groupings.iter().enumerate() {
            for pair in locations.windows(2) {
                let (begin, end) = (pair[0], pair[1]);
                if begin >= nwin {
                    continue;
                }
                let p = supports_max[begin];
                if (begin..=end).all(|w| supports_thresh[p][w])
                    && (p == grouping.0 || p == grouping.1)
                {
                    possible_regions.push((
                        rec_pot,
                        (
                            begin * self.step_size + self.win_size / 2,
                            end * self.step_size + self.win_size / 2,
                        ),
                    ));
                }
            }
        }

        let l = self.align[0].len();
        for (recomb_candidate, event) in possible_regions {
            let n_len = event.1.saturating_sub(event.0);
            if n_len == 0 {
                continue;
            }
            let start = event.0.min(l);
            let end = event.1.min(l);
            if start >= end {
                continue;
            }

            let others: Vec<usize> = trps
                .iter()
                .copied()
                .filter(|&t| t != recomb_candidate)
                .collect();

            let recom = &trp.sequences[recomb_candidate];
            let m = (start..end)
                .filter(|&k| others.iter().any(|&o| trp.sequences[o][k] == recom[k]))
                .count();

            let p = (0..l)
                .filter(|&k| others.iter().any(|&o| trp.sequences[o][k] == recom[k]))
                .count() as f64
                / l as f64;

            let mut val = 0.0f64;
            let log_n_fact: f64 = crate::stats::numpy_sum(
                &(1..=n_len).map(|x| (x as f64).ln()).collect::<Vec<f64>>(),
            );
            for i in m..n_len {
                let log_i_fact: f64 = crate::stats::numpy_sum(
                    &(1..=i).map(|x| (x as f64).ln()).collect::<Vec<f64>>(),
                );
                let log_ni_fact: f64 = crate::stats::numpy_sum(
                    &(1..=(n_len - i))
                        .map(|x| (x as f64).ln())
                        .collect::<Vec<f64>>(),
                );
                if log_i_fact + log_ni_fact != 0.0 {
                    val += (log_n_fact - (log_i_fact + log_ni_fact)
                        + p.powf(n_len as f64).ln()
                        + (1.0 - p).powf((n_len - i) as f64).ln())
                    .exp();
                }
            }

            if val != 0.0 {
                let rec_name = trp.names[recomb_candidate].clone();
                let parents: Vec<String> = others.iter().map(|&o| trp.names[o].clone()).collect();
                raw.push(Event {
                    recombinant: rec_name,
                    parents,
                    start: PyVal::Int(event.0 as i64),
                    end: PyVal::Int(event.1 as i64),
                    pvalue: PyVal::Float(val),
                });
            }
        }

        raw
    }

    /// Merge overlapping breakpoint locations, then keep regions whose
    /// (smallest) p-value is below `max_pvalue`.
    ///
    /// OpenRDP-Rust fix: uses the shared sort-and-sweep merge. Bootscan's own
    /// loop re-appended the last absorbed region after the sweep, so it was
    /// reported a second time as a separate event, and it kept the first
    /// region's p-value rather than the smallest.
    pub fn merge_breakpoints(&self, raw_results: Vec<Event>) -> Vec<Event> {
        let (keys, groups) = crate::common::group_events(raw_results);

        let mut results = Vec::new();
        for (ki, group) in groups.into_iter().enumerate() {
            let merged_regions = crate::common::merge_regions(group);

            for region in merged_regions {
                if region.2.as_f64() < self.max_pvalue {
                    results.push(Event {
                        recombinant: keys[ki].0.clone(),
                        parents: keys[ki].1.clone(),
                        start: region.0,
                        end: region.1,
                        pvalue: region.2,
                    });
                }
            }
        }
        results
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ev(start: i64, end: i64, p: f64) -> Event {
        Event {
            recombinant: "R".to_string(),
            parents: vec!["A".to_string(), "B".to_string()],
            start: PyVal::Int(start),
            end: PyVal::Int(end),
            pvalue: PyVal::Float(p),
        }
    }

    fn bootscan(max_pvalue: f64) -> Bootscan {
        Bootscan {
            win_size: 200,
            step_size: 20,
            num_replicates: 100,
            random_seed: 3,
            cutoff: 0.7,
            max_pvalue,
            use_distances: true,
            align: Vec::new(),
            ref_align: None,
        }
    }

    #[test]
    fn merge_does_not_duplicate_absorbed_region() {
        // The old loop returned [1, 20, 0.03] and a duplicate [5, 20, 0.01].
        let out = bootscan(0.05).merge_breakpoints(vec![ev(1, 10, 0.03), ev(5, 20, 0.01)]);
        assert_eq!(out.len(), 1);
        assert_eq!((out[0].start.as_int(), out[0].end.as_int()), (1, 20));
        assert_eq!(out[0].pvalue.as_f64(), 0.01);
    }

    #[test]
    fn merge_filters_on_smallest_p() {
        // [1, 20] passes on its smallest p (0.01); [100, 120] has none below 0.05.
        let out = bootscan(0.05).merge_breakpoints(vec![
            ev(1, 10, 0.2),
            ev(5, 20, 0.01),
            ev(100, 110, 0.3),
            ev(105, 120, 0.06),
        ]);
        assert_eq!(out.len(), 1);
        assert_eq!((out[0].start.as_int(), out[0].end.as_int()), (1, 20));
    }
}
