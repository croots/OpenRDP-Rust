//! Common data structures and algorithms shared by the detection methods.

use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead};

use crate::pyfmt::py_float_repr;
use crate::stats;

/// A nucleotide sequence, stored as uppercase ASCII bytes.
pub type Seq = Vec<u8>;

const DNA_ALPHABET: [u8; 6] = [b'A', b'T', b'G', b'C', b'-', b'N'];

/// Is the given byte one of A, T, G or C?
#[inline]
pub fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'T' | b'G' | b'C')
}

/// Read a FASTA stream, returning headers and (uppercased) sequences.
///
/// Mirrors `openrdp.common.read_fasta`.
pub fn read_fasta<R: BufRead>(mut reader: R) -> io::Result<(Vec<String>, Vec<String>)> {
    let mut headers = Vec::new();
    let mut seqs = Vec::new();
    let mut sequence = String::new();
    let mut header = String::new();

    let mut line = String::new();
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed_newline = line.trim_end_matches(['\n', '\r']);
        if trimmed_newline.starts_with('>') {
            if !sequence.is_empty() {
                headers.push(std::mem::take(&mut header));
                seqs.push(std::mem::take(&mut sequence));
            }
            header = trimmed_newline
                .trim_matches(|c| c == '>' || c == '\t' || c == '\n' || c == '\r')
                .to_string();
        } else {
            sequence.push_str(&trimmed_newline.to_uppercase());
        }
    }
    seqs.push(sequence);
    headers.push(header);
    Ok((headers, seqs))
}

/// Read a FASTA file from disk, validating that it contains at least one record.
pub fn read_fasta_path<P: AsRef<std::path::Path>>(
    path: P,
) -> io::Result<(Vec<String>, Vec<String>)> {
    let file = std::fs::File::open(path)?;
    let reader = io::BufReader::new(file);
    let (headers, seqs) = read_fasta(reader)?;
    if !headers.iter().any(|h| !h.is_empty()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "input does not appear to be in FASTA format",
        ));
    }
    Ok((headers, seqs))
}

/// Convert a list of sequences to a character matrix (list of byte vectors).
pub fn seqs_to_matrix(seqs: &[String]) -> Vec<Seq> {
    seqs.iter().map(|s| s.as_bytes().to_vec()).collect()
}

/// Proportion of differing nucleotides among positions where both sequences
/// have a canonical base (A, T, G or C).
pub fn percent_diff(s1: &[u8], s2: &[u8]) -> f64 {
    let mut diffs = 0usize;
    let mut num_valid = 0usize;
    for (a, b) in s1.iter().zip(s2.iter()) {
        if is_acgt(*a) && is_acgt(*b) {
            num_valid += 1;
            if a != b {
                diffs += 1;
            }
        }
    }
    if num_valid == 0 {
        0.0
    } else {
        diffs as f64 / num_valid as f64
    }
}

/// Jukes-Cantor pairwise distance.
pub fn jc_distance(s1: &[u8], s2: &[u8]) -> f64 {
    let p_dist = percent_diff(s1, s2);
    if p_dist >= 0.75 {
        return 1.0;
    }
    if p_dist == 0.0 {
        return 0.0;
    }
    -0.75 * (1.0 - (p_dist * 4.0 / 3.0)).ln()
}

/// Compute the chi-squared statistic and p-value for a 3x3 contingency table,
/// returning `None` when the table is degenerate (matching `calculate_chi2`).
pub fn calculate_chi2(c_table: &[[f64; 3]; 3]) -> (Option<f64>, Option<f64>) {
    let (c00, c01, c10, c11) = (c_table[0][0], c_table[0][1], c_table[1][0], c_table[1][1]);
    if (c00 > 0.0 && c01 > 0.0) || (c10 > 0.0 && c11 > 0.0) {
        let table = vec![
            c_table[0].to_vec(),
            c_table[1].to_vec(),
            c_table[2].to_vec(),
        ];
        let (chi2, p, _) = stats::chi2_contingency(&table, true);
        if chi2.is_nan() || p.is_nan() {
            return (None, None);
        }
        (Some(chi2), Some(p))
    } else {
        (None, None)
    }
}

/// Remove identical sequences from an alignment.
pub fn reduce_to_unique_seqs(aln: &[Seq]) -> Vec<Seq> {
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for seq in aln {
        if seen.insert(seq.clone()) {
            out.push(seq.clone());
        }
    }
    out
}

/// Check whether all items in a slice are equal.
pub fn all_items_equal(x: &[f64]) -> bool {
    if x.is_empty() {
        return true;
    }
    x.iter().all(|v| *v == x[0])
}

// ---------------------------------------------------------------------------
// UPGMA
// ---------------------------------------------------------------------------

/// A node in a UPGMA tree, stored in a flat arena.
#[derive(Clone, Debug)]
pub struct Node {
    pub left: Option<usize>,
    pub right: Option<usize>,
    pub name: String,
    pub dist: f64,
    pub p_dist: f64,
    pub terminal: bool,
}

impl Node {
    pub fn terminal(name: String) -> Self {
        Node {
            left: None,
            right: None,
            name,
            dist: 0.0,
            p_dist: 0.0,
            terminal: true,
        }
    }
}

/// Build terminal nodes and the pairwise difference matrix.
pub fn setup_upgma(seqs: &[Seq], names: &[String]) -> (Vec<Node>, Vec<Vec<f64>>) {
    let tree: Vec<Node> = names.iter().map(|n| Node::terminal(n.clone())).collect();
    let n = seqs.len();
    let mut matrix = vec![vec![0.0f64; n]; n];
    for y in 0..n {
        for x in y..n {
            let diffs = seqs[y]
                .iter()
                .zip(seqs[x].iter())
                .filter(|(a, b)| a != b)
                .count();
            matrix[y][x] = diffs as f64;
            matrix[x][y] = diffs as f64;
        }
    }
    (tree, matrix)
}

/// Recalculate the distance matrix after merging two clusters.
pub fn recalculate_dist(matrix: &[Vec<f64>], mut pos1: usize, mut pos2: usize) -> Vec<Vec<f64>> {
    if pos1 > pos2 {
        std::mem::swap(&mut pos1, &mut pos2);
    }
    let mut new_mat = matrix.to_vec();
    for i in 0..matrix.len() {
        if i != pos1 && i != pos2 {
            let avg = (matrix[pos1][i] + matrix[pos2][i]) / 2.0;
            new_mat[pos1][i] = avg;
            new_mat[i][pos1] = avg;
        }
    }
    new_mat.remove(pos2);
    for row in new_mat.iter_mut() {
        row.remove(pos2);
    }
    new_mat
}

/// Find the closest pair in a distance matrix.
pub fn find_min(matrix: &[Vec<f64>]) -> ((usize, usize), f64) {
    let mut smallest = f64::INFINITY;
    let mut ind = (0usize, 0usize);
    for i in 0..matrix.len() {
        for j in (i + 1)..matrix.len() {
            let value = matrix[i][j];
            if value < smallest {
                smallest = value;
                ind = (i, j);
            }
        }
    }
    (ind, smallest)
}

/// Agglomerative clustering. Returns the index of the root node and the final
/// distance matrix.
pub fn upgma(
    nodes: &mut Vec<Node>,
    headers: &mut Vec<usize>,
    matrix: &[Vec<f64>],
) -> (usize, Vec<Vec<f64>>) {
    if headers.len() == 1 {
        return (headers[0], matrix.to_vec());
    }

    let ((mut x, mut y), smallest) = find_min(matrix);
    if x > y {
        std::mem::swap(&mut x, &mut y);
    }
    let b_len = smallest / 2.0;

    let id1 = headers[x];
    let id2 = headers[y];
    let name = format!("{};{}", nodes[id1].name, nodes[id2].name);
    let new_idx = nodes.len();
    nodes.push(Node {
        left: Some(id1),
        right: Some(id2),
        name,
        dist: b_len,
        p_dist: 0.0,
        terminal: false,
    });
    nodes[id1].p_dist = b_len - nodes[id1].dist;
    nodes[id2].p_dist = b_len - nodes[id2].dist;

    headers[x] = new_idx;
    headers.remove(y);

    let new_matrix = recalculate_dist(matrix, x, y);
    upgma(nodes, headers, &new_matrix)
}

/// Distance between two terminal labels in a UPGMA tree.
pub fn find_dist(nodes: &[Node], curr: usize, n1: &str, n2: &str) -> (f64, bool) {
    let node = &nodes[curr];
    if node.terminal {
        if node.name == n1 || node.name == n2 {
            return (node.p_dist, true);
        }
        return (0.0, false);
    }

    let left = node.left.unwrap();
    let right = node.right.unwrap();
    let (l1, f1) = find_dist(nodes, left, n1, n2);
    let (l2, f2) = find_dist(nodes, right, n1, n2);

    if f1 && f2 {
        return (l1 + l2, true);
    }
    if f1 {
        return (l1 + node.p_dist, true);
    }
    if f2 {
        return (l2 + node.p_dist, true);
    }
    (0.0, false)
}

/// Determine which two of three sequences are most closely related.
pub fn find_parent(
    nodes: &[Node],
    root: usize,
    id1: &str,
    id2: &str,
    id3: &str,
) -> (String, String) {
    let d1 = find_dist(nodes, root, id1, id2).0;
    let d2 = find_dist(nodes, root, id1, id3).0;
    let d3 = find_dist(nodes, root, id2, id3).0;

    let res = [(d1, id1, id2), (d2, id1, id3), (d3, id2, id3)];
    let mut best = 0usize;
    let mut best_val = res[0].0;
    for (i, r) in res.iter().enumerate().skip(1) {
        if r.0 < best_val {
            best_val = r.0;
            best = i;
        }
    }
    (res[best].1.to_string(), res[best].2.to_string())
}

/// Identify the most likely recombinant sequence using the PhPr method.
pub fn identify_recombinant(trp: &Triplet, aln_pos: (usize, usize)) -> (String, Vec<String>) {
    let mut upstream: Vec<Vec<f64>> = Vec::with_capacity(3);
    let mut downstream: Vec<Vec<f64>> = Vec::with_capacity(3);

    for i in 0..trp.names.len() {
        let mut ups = Vec::new();
        let mut downs = Vec::new();
        for j in 0..trp.names.len() {
            if i != j {
                ups.push(jc_distance(
                    &trp.sequences[i][0..aln_pos.0],
                    &trp.sequences[j][0..aln_pos.0],
                ));
                downs.push(jc_distance(
                    &trp.sequences[i][aln_pos.1..],
                    &trp.sequences[j][aln_pos.1..],
                ));
            }
        }
        upstream.push(ups);
        downstream.push(downs);
    }

    let mut r_coeff = [0.0f64, 0.0, 0.0];
    if all_items_equal(&upstream[0]) || all_items_equal(&downstream[0]) {
        r_coeff[0] = f64::NAN;
    } else if all_items_equal(&upstream[1]) || all_items_equal(&downstream[1]) {
        r_coeff[1] = f64::NAN;
    } else if all_items_equal(&upstream[2]) || all_items_equal(&downstream[2]) {
        r_coeff[2] = f64::NAN;
    } else {
        r_coeff[0] = stats::pearson_r(&upstream[0], &downstream[0]);
        r_coeff[1] = stats::pearson_r(&upstream[1], &downstream[1]);
        r_coeff[2] = stats::pearson_r(&upstream[2], &downstream[2]);
    }

    // Emulate numpy.argmin: NaN propagates, so the first NaN wins; otherwise
    // the first strict minimum.
    let mut best = r_coeff.iter().position(|v| v.is_nan()).unwrap_or(0);
    if !r_coeff[best].is_nan() {
        let mut best_val = r_coeff[0];
        for (i, v) in r_coeff.iter().enumerate().skip(1) {
            if *v < best_val {
                best_val = *v;
                best = i;
            }
        }
    }

    let mut names = trp.names.clone();
    let rec_name = names.remove(best);
    (rec_name, names)
}

// ---------------------------------------------------------------------------
// Triplets
// ---------------------------------------------------------------------------

/// The index tuple that produced a triplet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TripletIdxs {
    Single(usize, usize, usize),
    Ref {
        query: usize,
        ref1: usize,
        ref2: usize,
    },
}

/// A triplet of aligned sequences and its polymorphic / informative sites.
#[derive(Clone, Debug)]
pub struct Triplet {
    pub sequences: Vec<Seq>,
    pub names: Vec<String>,
    pub idxs: TripletIdxs,
    pub poly_sites_align: Vec<Seq>,
    pub poly_sites: Vec<usize>,
    pub info_sites_align: Vec<Seq>,
    pub info_sites: Vec<usize>,
    pub uninfo_sites: Vec<usize>,
}

impl Triplet {
    pub fn new(sequences: Vec<Seq>, names: Vec<String>, idxs: TripletIdxs) -> Self {
        let (poly_sites_align, poly_sites) = remove_monomorphic_sites(&sequences);
        let (info_sites_align, info_sites, uninfo_sites) = remove_uninformative_sites(&sequences);
        Triplet {
            sequences,
            names,
            idxs,
            poly_sites_align,
            poly_sites,
            info_sites_align,
            info_sites,
            uninfo_sites,
        }
    }

    pub fn get_sequence_name(&self, trp_idx: usize) -> &str {
        &self.names[trp_idx]
    }

    pub fn get_triplets(&self) -> &[Seq] {
        &self.sequences
    }

    pub fn get_trp_names(&self) -> &[String] {
        &self.names
    }

    /// Set the size of a sliding window (fixed or variable).
    pub fn get_win_size(
        &self,
        offset: usize,
        win_size: usize,
        fixed_win_size: bool,
        num_var_sites: usize,
        frac_var_sites: f64,
    ) -> f64 {
        if fixed_win_size {
            return win_size as f64;
        }

        if (self.poly_sites.len() as f64) > 1.5 * win_size as f64 {
            return py_round(0.75 * self.poly_sites.len() as f64);
        }

        if num_var_sites > 0 {
            let curr = num_var_sites - 1;
            return self.poly_sites[curr] as f64 + offset as f64;
        }

        let mut num = 1usize;
        let mut frac = 0.0f64;
        while frac < frac_var_sites {
            for &var_site in &self.poly_sites {
                frac = num as f64 / var_site as f64;
                num += 1;
            }
        }
        py_round(frac * num as f64)
    }
}

/// Python's `round` (half-to-even) for floats.
pub fn py_round(x: f64) -> f64 {
    x.round_ties_even()
}

/// Indices of polymorphic sites and the alignment restricted to them.
pub fn remove_monomorphic_sites(sequences: &[Seq]) -> (Vec<Seq>, Vec<usize>) {
    let ncols = sequences.first().map(|s| s.len()).unwrap_or(0);
    let mut sites = Vec::new();
    for i in 0..ncols {
        let first = sequences[0][i];
        if sequences.iter().any(|s| s[i] != first) {
            sites.push(i);
        }
    }
    let align = subset_columns(sequences, &sites);
    (align, sites)
}

/// Informative sites (exactly two distinct states) and their complement.
pub fn remove_uninformative_sites(sequences: &[Seq]) -> (Vec<Seq>, Vec<usize>, Vec<usize>) {
    let ncols = sequences.first().map(|s| s.len()).unwrap_or(0);
    let mut infor = Vec::new();
    let mut uninfor = Vec::new();
    for i in 0..ncols {
        let a = sequences[0][i];
        let b = sequences[1][i];
        let c = sequences[2][i];
        let distinct = 1 + usize::from(b != a) + usize::from(c != a && c != b);
        if distinct == 2 {
            infor.push(i);
        } else {
            uninfor.push(i);
        }
    }
    let align = subset_columns(sequences, &infor);
    (align, infor, uninfor)
}

fn subset_columns(sequences: &[Seq], sites: &[usize]) -> Vec<Seq> {
    sequences
        .iter()
        .map(|s| sites.iter().map(|&i| s[i]).collect())
        .collect()
}

/// Lazily generate all combinations of `k` indices from `0..n`.
#[derive(Clone, Debug)]
pub struct Combinations {
    n: usize,
    k: usize,
    indices: Vec<usize>,
    first: bool,
    done: bool,
}

impl Combinations {
    pub fn new(n: usize, k: usize) -> Self {
        let done = k > n;
        Combinations {
            n,
            k,
            indices: (0..k).collect(),
            first: true,
            done,
        }
    }
}

impl Iterator for Combinations {
    type Item = Vec<usize>;

    fn next(&mut self) -> Option<Vec<usize>> {
        if self.done {
            return None;
        }
        if self.first {
            self.first = false;
            return Some(self.indices.clone());
        }
        let mut i = self.k;
        while i > 0 {
            i -= 1;
            if self.indices[i] != i + self.n - self.k {
                self.indices[i] += 1;
                for j in (i + 1)..self.k {
                    self.indices[j] = self.indices[j - 1] + 1;
                }
                return Some(self.indices.clone());
            }
        }
        self.done = true;
        None
    }
}

/// Iterator over triplet index tuples, matching `TripletGenerator`.
pub struct TripletIdxGenerator {
    query_comb: Combinations,
    ref_comb: Option<Combinations>,
    n_ref: usize,
    current_query: Option<Vec<usize>>,
    done: bool,
}

impl TripletIdxGenerator {
    pub fn new(n: usize, n_ref: Option<usize>) -> Self {
        match n_ref {
            Some(m) => TripletIdxGenerator {
                query_comb: Combinations::new(n, 1),
                ref_comb: Some(Combinations::new(m, 2)),
                n_ref: m,
                current_query: None,
                done: false,
            },
            None => TripletIdxGenerator {
                query_comb: Combinations::new(n, 3),
                ref_comb: None,
                n_ref: 0,
                current_query: None,
                done: false,
            },
        }
    }
}

impl Iterator for TripletIdxGenerator {
    type Item = TripletIdxs;

    fn next(&mut self) -> Option<TripletIdxs> {
        if self.done {
            return None;
        }
        if self.ref_comb.is_none() {
            return match self.query_comb.next() {
                Some(v) => Some(TripletIdxs::Single(v[0], v[1], v[2])),
                None => {
                    self.done = true;
                    None
                }
            };
        }

        loop {
            if let Some(q) = self.current_query.clone() {
                if let Some(r) = self.ref_comb.as_mut().unwrap().next() {
                    return Some(TripletIdxs::Ref {
                        query: q[0],
                        ref1: r[0],
                        ref2: r[1],
                    });
                }
            }
            match self.query_comb.next() {
                Some(q) => {
                    self.current_query = Some(q);
                    self.ref_comb = Some(Combinations::new(self.n_ref, 2));
                }
                None => {
                    self.done = true;
                    return None;
                }
            }
        }
    }
}

/// Build a `Triplet` from an index tuple.
pub fn build_triplet(
    alignment: &[Seq],
    names: &[String],
    ref_align: Option<&[Seq]>,
    ref_names: Option<&[String]>,
    idxs: TripletIdxs,
) -> Triplet {
    match idxs {
        TripletIdxs::Single(i, j, k) => Triplet::new(
            vec![
                alignment[i].clone(),
                alignment[j].clone(),
                alignment[k].clone(),
            ],
            vec![names[i].clone(), names[j].clone(), names[k].clone()],
            idxs,
        ),
        TripletIdxs::Ref { query, ref1, ref2 } => {
            let ra = ref_align.expect("reference alignment required");
            let rn = ref_names.expect("reference names required");
            Triplet::new(
                vec![alignment[query].clone(), ra[ref1].clone(), ra[ref2].clone()],
                vec![names[query].clone(), rn[ref1].clone(), rn[ref2].clone()],
                idxs,
            )
        }
    }
}

/// The valid DNA alphabet used by the reference implementation.
pub fn dna_alphabet() -> &'static [u8] {
    &DNA_ALPHABET
}

// ---------------------------------------------------------------------------
// Breakpoint merging
// ---------------------------------------------------------------------------

/// A value that behaves like a Python scalar for sorting / formatting.
#[derive(Clone, Debug)]
pub enum PyVal {
    Int(i64),
    Float(f64),
    Str(String),
}

impl PartialEq for PyVal {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (PyVal::Int(a), PyVal::Int(b)) => a == b,
            (PyVal::Float(a), PyVal::Float(b)) => a == b,
            (PyVal::Str(a), PyVal::Str(b)) => a == b,
            _ => false,
        }
    }
}

impl Eq for PyVal {}

impl PartialOrd for PyVal {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for PyVal {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        match (self, other) {
            (PyVal::Int(a), PyVal::Int(b)) => a.cmp(b),
            (PyVal::Float(a), PyVal::Float(b)) => {
                a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal)
            }
            (PyVal::Str(a), PyVal::Str(b)) => a.cmp(b),
            // Cross-variant comparisons never occur in practice.
            (PyVal::Int(_), _) => std::cmp::Ordering::Less,
            (_, PyVal::Int(_)) => std::cmp::Ordering::Greater,
            (PyVal::Float(_), PyVal::Str(_)) => std::cmp::Ordering::Less,
            (PyVal::Str(_), PyVal::Float(_)) => std::cmp::Ordering::Greater,
        }
    }
}

impl PyVal {
    pub fn as_int(&self) -> i64 {
        match self {
            PyVal::Int(v) => *v,
            PyVal::Float(v) => *v as i64,
            PyVal::Str(s) => s.parse().unwrap_or(0),
        }
    }

    pub fn as_f64(&self) -> f64 {
        match self {
            PyVal::Int(v) => *v as f64,
            PyVal::Float(v) => *v,
            PyVal::Str(s) => s.parse().unwrap_or(0.0),
        }
    }

    /// Python `str()` semantics.
    pub fn py_str(&self) -> String {
        match self {
            PyVal::Int(v) => v.to_string(),
            PyVal::Float(v) => py_float_repr(*v),
            PyVal::Str(s) => s.clone(),
        }
    }

    pub fn is_int(&self) -> bool {
        matches!(self, PyVal::Int(_))
    }
}

/// A detected recombination event.
#[derive(Clone, Debug, PartialEq)]
pub struct Event {
    pub recombinant: String,
    pub parents: Vec<String>,
    pub start: PyVal,
    pub end: PyVal,
    pub pvalue: PyVal,
}

impl Event {
    pub fn new_int(
        recombinant: String,
        parents: Vec<String>,
        start: i64,
        end: i64,
        pvalue: f64,
    ) -> Self {
        Event {
            recombinant,
            parents,
            start: PyVal::Int(start),
            end: PyVal::Int(end),
            pvalue: PyVal::Float(pvalue),
        }
    }
}

impl PartialOrd for Event {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Eq for Event {}

impl Ord for Event {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.recombinant
            .cmp(&other.recombinant)
            .then_with(|| self.parents.cmp(&other.parents))
            .then_with(|| self.start.cmp(&other.start))
            .then_with(|| self.end.cmp(&other.end))
            .then_with(|| self.pvalue.cmp(&other.pvalue))
    }
}

pub type Region = (PyVal, PyVal, PyVal);

/// Sort raw events and group their regions by (recombinant, sorted parents),
/// with groups in first-seen order (the iteration order of the Python dict).
/// The index map keeps this O(n); a linear search over the keys was
/// O(n * groups) and dominated large runs (about 270 s for 100 sequences).
pub fn group_events(raw_results: Vec<Event>) -> (Vec<(String, Vec<String>)>, Vec<Vec<Region>>) {
    let mut raw = raw_results;
    raw.sort();

    let mut keys: Vec<(String, Vec<String>)> = Vec::new();
    let mut groups: Vec<Vec<Region>> = Vec::new();
    let mut index: HashMap<(String, Vec<String>), usize> = HashMap::new();

    for e in raw {
        let mut parents = e.parents;
        parents.sort();
        let key = (e.recombinant, parents);
        let idx = match index.get(&key) {
            Some(&i) => i,
            None => {
                let i = keys.len();
                index.insert(key.clone(), i);
                keys.push(key);
                groups.push(Vec::new());
                i
            }
        };
        groups[idx].push((e.start, e.end, e.pvalue));
    }
    (keys, groups)
}

/// Numeric value of a coordinate or p-value. 3Seq reports coordinates and
/// p-values as strings, so values are
/// compared as numbers, never as text (`"100" < "20"` as text). A value that
/// does not parse is NaN, so it never wins a minimum.
fn num(v: &PyVal) -> f64 {
    match v {
        PyVal::Int(i) => *i as f64,
        PyVal::Float(f) => *f,
        PyVal::Str(s) => s.trim().parse().unwrap_or(f64::NAN),
    }
}

/// Merge overlapping or touching intervals with a sort-and-sweep, e.g.
/// `[1, 5]` and `[3, 7]` become `[1, 7]`. Each merged interval reports the
/// smallest p-value among the intervals it absorbed. Original values are kept
/// (not re-typed), so output formatting is unchanged.
///
/// OpenRDP-Rust fix: the Python `merge_breakpoints` removed items from the list
/// it was iterating over, silently dropping every other separate region, and
/// kept the p-value of whichever region came first. Bootscan's own merge
/// re-emitted the last absorbed region as an extra event.
pub fn merge_regions(mut regions: Vec<Region>) -> Vec<Region> {
    // Stable sort, so ties keep the (deterministic) raw-event order.
    regions.sort_by(|a, b| {
        num(&a.0)
            .total_cmp(&num(&b.0))
            .then_with(|| num(&a.1).total_cmp(&num(&b.1)))
    });
    let mut merged: Vec<Region> = Vec::with_capacity(regions.len());
    for r in regions {
        match merged.last_mut() {
            Some(cur) if num(&r.0) <= num(&cur.1) => {
                if num(&r.1) > num(&cur.1) {
                    cur.1 = r.1;
                }
                if num(&r.2) < num(&cur.2) {
                    cur.2 = r.2;
                }
            }
            _ => merged.push(r),
        }
    }
    merged
}

/// Merge overlapping breakpoint locations per (recombinant, parents) group.
/// Corrected counterpart of `openrdp.common.merge_breakpoints`; the patched
/// reference implements the same algorithm.
pub fn merge_breakpoints(raw_results: Vec<Event>) -> Vec<Event> {
    let (keys, groups) = group_events(raw_results);
    let mut results = Vec::new();
    for ((recombinant, parents), group) in keys.into_iter().zip(groups) {
        for (start, end, pvalue) in merge_regions(group) {
            results.push(Event {
                recombinant: recombinant.clone(),
                parents: parents.clone(),
                start,
                end,
                pvalue,
            });
        }
    }
    results
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ev(rec: &str, start: PyVal, end: PyVal, p: PyVal) -> Event {
        Event {
            recombinant: rec.to_string(),
            parents: vec!["B".to_string(), "A".to_string()],
            start,
            end,
            pvalue: p,
        }
    }

    fn spans(events: &[Event]) -> Vec<(i64, i64, f64)> {
        events
            .iter()
            .map(|e| (e.start.as_int(), e.end.as_int(), e.pvalue.as_f64()))
            .collect()
    }

    fn int_ev(start: i64, end: i64, p: f64) -> Event {
        ev("R", PyVal::Int(start), PyVal::Int(end), PyVal::Float(p))
    }

    #[test]
    fn merge_keeps_every_disjoint_region() {
        // The Python loop dropped the 2nd and 4th of these.
        let raw = vec![
            int_ev(10, 20, 0.1),
            int_ev(30, 40, 0.2),
            int_ev(50, 60, 0.3),
            int_ev(70, 80, 0.4),
        ];
        assert_eq!(
            spans(&merge_breakpoints(raw)),
            vec![(10, 20, 0.1), (30, 40, 0.2), (50, 60, 0.3), (70, 80, 0.4)]
        );
    }

    #[test]
    fn merge_overlap_touching_containment_and_min_p() {
        let raw = vec![
            int_ev(300, 330, 0.04),
            int_ev(40, 60, 0.001), // overlaps [10, 50]; smallest p
            int_ev(10, 50, 0.03),
            int_ev(60, 70, 0.02),   // touches 60: merged
            int_ev(15, 25, 0.5),    // contained
            int_ev(331, 340, 0.01), // starts after 330: separate
        ];
        assert_eq!(
            spans(&merge_breakpoints(raw)),
            vec![(10, 70, 0.001), (300, 330, 0.04), (331, 340, 0.01)]
        );
    }

    #[test]
    fn merge_compares_string_values_numerically() {
        // 3Seq reports coordinates and p-values as strings. As text, "100" < "20"
        // and "1e-05" > "0.5".
        let s = |v: &str| PyVal::Str(v.to_string());
        let raw = vec![
            ev("R", s("20"), s("90"), s("0.5")),
            ev("R", s("80"), s("100"), s("1e-05")),
            ev("R", s("150"), s("200"), s("0.2")),
        ];
        let out = merge_breakpoints(raw);
        assert_eq!(out.len(), 2);
        assert_eq!(out[0].start, s("20"));
        assert_eq!(out[0].end, s("100"));
        assert_eq!(out[0].pvalue, s("1e-05")); // original text kept
        assert_eq!(out[1].start, s("150"));
    }

    #[test]
    fn merge_groups_by_recombinant_and_unordered_parents() {
        let mut other = int_ev(10, 20, 0.1);
        other.parents.reverse(); // same pair, other order: same group
        let raw = vec![
            int_ev(15, 30, 0.2),
            other,
            ev("S", PyVal::Int(10), PyVal::Int(20), PyVal::Float(0.3)),
        ];
        let out = merge_breakpoints(raw);
        assert_eq!(spans(&out), vec![(10, 30, 0.1), (10, 20, 0.3)]);
        assert_eq!(out[0].parents, vec!["A".to_string(), "B".to_string()]);
    }

    fn matrix_from(rows: &[[f64; 4]]) -> Vec<Vec<f64>> {
        rows.iter().map(|r| r.to_vec()).collect()
    }

    #[test]
    fn percent_diff_and_jc() {
        let a = b"ATGCTGACGACGTAGCAGGTAA".to_vec();
        let b = b"AACCTTGGTGCGAAATGCAAGT".to_vec();
        assert!((percent_diff(&a, &b) - 0.7272727272727273).abs() < 1e-15);
        assert!((jc_distance(&a, &b) - 2.6223806710998607).abs() < 1e-12);
    }

    #[test]
    fn recalculate_dist_works() {
        let mut m = matrix_from(&[
            [0.0, 1.0, 3.0, 4.0],
            [1.0, 0.0, 2.0, 3.0],
            [0.0, 0.0, 0.0, 3.0],
            [0.0, 0.0, 0.0, 0.0],
        ]);
        for i in 0..4 {
            for j in 0..i {
                m[i][j] = m[j][i];
            }
        }
        let out = recalculate_dist(&m, 1, 0);
        assert_eq!(out.len(), 3);
        assert!((out[0][1] - 2.5).abs() < 1e-12);
        assert!((out[0][2] - 3.5).abs() < 1e-12);
        assert!((out[1][2] - 3.0).abs() < 1e-12);
    }

    #[test]
    fn upgma_tree_structure() {
        let matrix = vec![
            vec![0.0, 1.0, 3.0, 9.0],
            vec![1.0, 0.0, 2.0, 4.0],
            vec![3.0, 2.0, 0.0, 5.0],
            vec![9.0, 4.0, 5.0, 0.0],
        ];
        let mut nodes: Vec<Node> = ["a", "b", "c", "d"]
            .iter()
            .map(|n| Node::terminal(n.to_string()))
            .collect();
        let mut headers = vec![0usize, 1, 2, 3];
        let (root, _) = upgma(&mut nodes, &mut headers, &matrix);
        assert_eq!(nodes[root].name, "a;b;c;d");
        assert!((nodes[root].dist - 2.875).abs() < 1e-9);
        let left = nodes[root].left.unwrap();
        assert_eq!(nodes[left].name, "a;b;c");
        let c = nodes[left].right.unwrap();
        assert_eq!(nodes[c].name, "c");
        assert!((nodes[c].p_dist - 1.25).abs() < 1e-9);
        let ab = nodes[left].left.unwrap();
        assert_eq!(nodes[ab].name, "a;b");
        let a = nodes[ab].left.unwrap();
        let b = nodes[ab].right.unwrap();
        assert_eq!(nodes[a].name, "a");
        assert_eq!(nodes[b].name, "b");
        assert!((nodes[a].p_dist - 0.5).abs() < 1e-9);
        assert!((nodes[b].p_dist - 0.5).abs() < 1e-9);
    }

    #[test]
    fn triplet_sites_short() {
        let aln = vec![
            b"ATGCTGACGACGTAGCAGGTAA".to_vec(),
            b"AACCTTGGTGCGAAATGCAAGT".to_vec(),
            b"AGCTGACAGCGATGAGCGAATG".to_vec(),
        ];
        let names = vec!["A".to_string(), "B".to_string(), "C".to_string()];
        let trp = Triplet::new(aln, names, TripletIdxs::Single(0, 1, 2));
        assert_eq!(trp.poly_sites, (1..=21).collect::<Vec<usize>>());
        let (_, infor, uninfor) = remove_uninformative_sites(&trp.sequences);
        assert_eq!(infor, vec![2, 3, 4, 8, 10, 11, 12, 13, 14, 17, 18, 19]);
        assert_eq!(uninfor, vec![0, 1, 5, 6, 7, 9, 15, 16, 20, 21]);
    }

    #[test]
    fn window_size_matches_python() {
        let aln = vec![
            b"ATGCTGACGACGTAGCAGGTAA".to_vec(),
            b"AACCTTGGTGCGAAATGCAAGT".to_vec(),
            b"AGCTGACAGCGATGAGCGAATG".to_vec(),
        ];
        let trp = Triplet::new(
            aln,
            vec!["A".to_string(), "B".to_string(), "C".to_string()],
            TripletIdxs::Single(0, 1, 2),
        );
        assert_eq!(trp.get_win_size(0, 3, true, 3, 0.0), 3.0);
        assert_eq!(trp.get_win_size(0, 8, false, 3, 0.0), 16.0);
        assert_eq!(trp.get_win_size(0, 14, false, 3, 0.0), 3.0);
        assert_eq!(trp.get_win_size(0, 14, false, 0, 0.05), 22.0);
    }

    #[test]
    fn triplet_generator_counts() {
        let n = 5usize;
        let count = TripletIdxGenerator::new(n, None).count();
        assert_eq!(count, 10);
        let count_r = TripletIdxGenerator::new(n, Some(2)).count();
        assert_eq!(count_r, 5);
    }
}
