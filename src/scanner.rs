//! Scanner orchestration: importing alignments, running methods, merging results.

use std::collections::HashSet;
use std::io::Write;
use std::path::Path;

use anyhow::{bail, Result};
use rayon::iter::{ParallelBridge, ParallelIterator};

use crate::common::{
    build_triplet, merge_breakpoints, read_fasta_path, setup_upgma, upgma, Event, Node, Seq,
    TripletIdxGenerator,
};
use crate::config::Config;
use crate::methods::bootscan::{Bootscan, BootscanMatrices};
use crate::methods::chimaera::Chimaera;
use crate::methods::geneconv::GeneConv;
use crate::methods::maxchi::MaxChi;
use crate::methods::rdp::RdpMethod;
use crate::methods::siscan::Siscan;
use crate::methods::threeseq::ThreeSeq;
use crate::pyfmt::py_fmt_sci;

/// Identifiers for the available recombination detection methods.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum MethodKind {
    Geneconv,
    Bootscan,
    Maxchi,
    Siscan,
    Chimaera,
    Threeseq,
    Rdp,
}

impl MethodKind {
    pub const ALL: [MethodKind; 7] = [
        MethodKind::Geneconv,
        MethodKind::Bootscan,
        MethodKind::Maxchi,
        MethodKind::Siscan,
        MethodKind::Chimaera,
        MethodKind::Threeseq,
        MethodKind::Rdp,
    ];

    pub fn alias(&self) -> &'static str {
        match self {
            MethodKind::Geneconv => "geneconv",
            MethodKind::Bootscan => "bootscan",
            MethodKind::Maxchi => "maxchi",
            MethodKind::Siscan => "siscan",
            MethodKind::Chimaera => "chimaera",
            MethodKind::Threeseq => "threeseq",
            MethodKind::Rdp => "rdp",
        }
    }

    /// The display key used by the console table (`aliases[alias]['key']`).
    pub fn key(&self) -> &'static str {
        match self {
            MethodKind::Geneconv => "Geneconv",
            MethodKind::Bootscan => "Bootscan",
            MethodKind::Maxchi => "MaxChi",
            MethodKind::Siscan => "Siscan",
            MethodKind::Chimaera => "Chimaera",
            MethodKind::Threeseq => "3Seq",
            MethodKind::Rdp => "RDP",
        }
    }

    /// The method name used in CSV output (`method.title()`).
    pub fn title(&self) -> &'static str {
        match self {
            MethodKind::Geneconv => "Geneconv",
            MethodKind::Bootscan => "Bootscan",
            MethodKind::Maxchi => "Maxchi",
            MethodKind::Siscan => "Siscan",
            MethodKind::Chimaera => "Chimaera",
            MethodKind::Threeseq => "Threeseq",
            MethodKind::Rdp => "Rdp",
        }
    }

    pub fn from_alias(s: &str) -> Option<Self> {
        MethodKind::ALL.iter().copied().find(|m| m.alias() == s)
    }
}

/// Results of a scan, preserving the fixed method ordering.
#[derive(Clone, Debug, Default)]
pub struct ScanResults {
    pub dict: Vec<(MethodKind, Vec<Event>)>,
}

impl ScanResults {
    pub fn empty() -> Self {
        ScanResults {
            dict: MethodKind::ALL.iter().map(|&m| (m, Vec::new())).collect(),
        }
    }

    pub fn get(&self, method: MethodKind) -> Option<&Vec<Event>> {
        self.dict.iter().find(|(m, _)| *m == method).map(|(_, v)| v)
    }

    /// Write CSV output, mirroring `ScanResults.write`.
    pub fn write_csv<W: Write>(&self, w: &mut W) -> std::io::Result<()> {
        writeln!(w, "Method,Start,End,Recombinant,Parent1,Parent2,Pvalue")?;
        for (method, events) in &self.dict {
            for e in events {
                if *method == MethodKind::Geneconv {
                    writeln!(
                        w,
                        "Geneconv,{},{},{},{},{},{}",
                        e.start.py_str(),
                        e.end.py_str(),
                        e.recombinant,
                        e.parents.first().cloned().unwrap_or_default(),
                        e.parents.get(1).cloned().unwrap_or_default(),
                        e.pvalue.py_str()
                    )?;
                } else {
                    writeln!(
                        w,
                        "{},{},{},{},{},{},{}",
                        method.title(),
                        e.start.py_str(),
                        e.end.py_str(),
                        e.recombinant,
                        e.parents.first().cloned().unwrap_or_default(),
                        e.parents.get(1).cloned().unwrap_or_default(),
                        e.pvalue.py_str()
                    )?;
                }
            }
        }
        Ok(())
    }

    /// Console table, mirroring `ScanResults.__str__`.
    pub fn display(&self) -> String {
        let mut out = String::from("\n");
        out.push_str(
            &[
                "Method  ",
                "Start",
                "End",
                "Recombinant",
                "Parent1",
                "Parent2",
                "Pvalue",
            ]
            .join("\t"),
        );
        out.push('\n');
        out.push_str(&"-".repeat(72));
        out.push('\n');

        for (method, events) in &self.dict {
            let key = method.key();
            for e in events {
                let p1 = e.parents.first().cloned().unwrap_or_default();
                let p2 = e.parents.get(1).cloned().unwrap_or_default();
                out.push_str(&format!(
                    "{key:<8}\t{}\t{}\t{:<11}\t{:<7}\t{:<7}\t{}\n",
                    e.start.py_str(),
                    e.end.py_str(),
                    e.recombinant,
                    p1,
                    p2,
                    py_fmt_sci(e.pvalue.as_f64(), 2)
                ));
            }
        }
        out
    }
}

#[derive(Default)]
struct Accum {
    bootscan: Vec<Event>,
    maxchi: Vec<Event>,
    siscan: Vec<Event>,
    chimaera: Vec<Event>,
    rdp: Vec<Event>,
}

fn merge_accum(mut a: Accum, mut b: Accum) -> Accum {
    a.bootscan.append(&mut b.bootscan);
    a.maxchi.append(&mut b.maxchi);
    a.siscan.append(&mut b.siscan);
    a.chimaera.append(&mut b.chimaera);
    a.rdp.append(&mut b.rdp);
    a
}

/// The main entry point, mirroring `openrdp.Scanner`.
pub struct Scanner {
    pub methods: Vec<MethodKind>,
    pub verbose: bool,
    pub seed: i64,
    pub fail: usize,
    pub config: Config,
    pub seq_names: Vec<String>,
    pub alignment: Vec<Seq>,
    pub ref_names: Vec<String>,
    pub ref_align: Option<Vec<Seq>>,
}

impl Scanner {
    pub fn new(
        cfg: Option<&Path>,
        methods: Vec<MethodKind>,
        verbose: bool,
        seed: i64,
        fail: usize,
    ) -> Result<Self> {
        let config = match cfg {
            Some(path) => {
                if !path.exists() {
                    bail!("ERROR: {} does not exist", path.display());
                }
                Config::from_file(path)?
            }
            None => Config::parse(include_str!("../default.ini")),
        };
        Ok(Scanner {
            methods,
            verbose,
            seed,
            fail,
            config,
            seq_names: Vec::new(),
            alignment: Vec::new(),
            ref_names: Vec::new(),
            ref_align: None,
        })
    }

    fn print(&self, msg: &str) {
        if self.verbose {
            println!("{msg}");
        }
    }

    /// Import a FASTA alignment, validating and de-duplicating sequences.
    pub fn import_data<P: AsRef<Path>>(&mut self, infile: P, is_ref: bool) -> Result<()> {
        let (names, raw_seqs) = read_fasta_path(&infile)?;

        let seqlens: HashSet<usize> = raw_seqs.iter().map(|s| s.len()).collect();
        if seqlens.len() > 1 {
            bail!(
                "Error: {} does not appear to contain a valid alignment!",
                infile.as_ref().display()
            );
        }

        let mut unique_seqs: Vec<Seq> = Vec::new();
        let mut unique_names: Vec<String> = Vec::new();
        let mut seen: HashSet<Seq> = HashSet::new();

        for (label, seq) in names.iter().zip(raw_seqs.iter()) {
            let bytes = seq.as_bytes().to_vec();
            if seen.contains(&bytes) {
                if let Some(pos) = unique_seqs.iter().position(|s| s == &bytes) {
                    self.print(&format!("{label} is a duplicate of {}", unique_names[pos]));
                }
                continue;
            }
            let invalid: Vec<u8> = bytes
                .iter()
                .copied()
                .filter(|b| !crate::common::dna_alphabet().contains(b))
                .collect();
            if !invalid.is_empty() {
                let chars = invalid.iter().map(|&b| b as char).collect::<String>();
                bail!(
                    "Alignment contains invalid characters {chars}.\nSequences can only contain A,T,G,C,-,N."
                );
            }
            seen.insert(bytes.clone());
            unique_seqs.push(bytes);
            unique_names.push(label.clone());
        }

        if is_ref {
            self.ref_names = unique_names;
            self.ref_align = Some(unique_seqs);
        } else {
            self.seq_names = unique_names;
            self.alignment = unique_seqs;
        }
        Ok(())
    }

    /// Run the selected recombination detection analyses.
    pub fn run_scans<P: AsRef<Path>>(
        &mut self,
        infile: P,
        ref_file: Option<P>,
    ) -> Result<ScanResults> {
        let selected: Vec<MethodKind> = MethodKind::ALL
            .iter()
            .copied()
            .filter(|m| self.methods.contains(m))
            .collect();
        if selected.is_empty() {
            return Ok(ScanResults::empty());
        }

        self.import_data(&infile, false)?;
        if let Some(rf) = &ref_file {
            self.import_data(rf, true)?;
        }

        let n_cols = self.alignment[0].len();
        let n_seqs = self.alignment.len();
        let has_ref = self.ref_align.is_some();

        let maxchi = selected
            .contains(&MethodKind::Maxchi)
            .then(|| MaxChi::from_settings(&self.config.section_map("MaxChi"), n_cols));
        let chimaera = selected
            .contains(&MethodKind::Chimaera)
            .then(|| Chimaera::from_settings(&self.config.section_map("Chimaera"), n_cols));
        let siscan = selected.contains(&MethodKind::Siscan).then(|| {
            Siscan::from_settings(&self.config.section_map("Siscan"), self.alignment.clone())
        });
        let rdp = selected
            .contains(&MethodKind::Rdp)
            .then(|| RdpMethod::from_settings(&self.config.section_map("RDP"), n_seqs));
        let bootscan = selected.contains(&MethodKind::Bootscan).then(|| {
            Bootscan::from_settings(
                &self.config.section_map("Bootscan"),
                self.alignment.clone(),
                self.ref_align.clone(),
            )
        });

        // UPGMA tree for SiScan.
        let (mut nodes, matrix) = setup_upgma(&self.alignment, &self.seq_names);
        let mut headers: Vec<usize> = (0..self.alignment.len()).collect();
        let (root, _) = upgma(&mut nodes, &mut headers, &matrix);
        let nodes: Vec<Node> = nodes;

        let mats: Option<BootscanMatrices> = bootscan.as_ref().map(|b| b.scanning_phase());

        let n_ref = self.ref_align.as_ref().map(|r| r.len());
        let ref_align_ref: Option<&[Seq]> = self.ref_align.as_deref();
        let ref_names_ref: Option<&[String]> = if has_ref {
            Some(self.ref_names.as_slice())
        } else {
            None
        };
        let accum = TripletIdxGenerator::new(n_seqs, n_ref)
            .par_bridge()
            .fold(Accum::default, |mut acc, idx| {
                let mut trp = build_triplet(
                    &self.alignment,
                    &self.seq_names,
                    ref_align_ref,
                    ref_names_ref,
                    idx,
                );
                // Execution order mirrors the Python `tmethods` dict order:
                // bootscan, maxchi, siscan, chimaera, rdp. SiScan mutates the
                // triplet in place, so it must run before chimaera/rdp.
                if let (Some(b), Some(m)) = (&bootscan, &mats) {
                    acc.bootscan.extend(b.execute(idx, &trp, m));
                }
                if let Some(mc) = &maxchi {
                    acc.maxchi.extend(mc.execute(&trp, self.fail));
                }
                if let Some(sc) = &siscan {
                    acc.siscan
                        .extend(sc.execute(&mut trp, &nodes, root, self.seed));
                }
                if let Some(ch) = &chimaera {
                    acc.chimaera.extend(ch.execute(&trp, self.fail));
                }
                if let Some(r) = &rdp {
                    acc.rdp.extend(r.execute(&trp));
                }
                acc
            })
            .reduce(Accum::default, merge_accum);

        let mut results = ScanResults::empty();

        if selected.contains(&MethodKind::Geneconv) {
            let geneconv = GeneConv::from_settings(&self.config.section_map("Geneconv"));
            self.print("Starting GENECONV Analysis");
            let events = geneconv.execute(infile.as_ref())?;
            self.print("Finished GENECONV Analysis");
            results.dict[0].1 = events;
        }
        if selected.contains(&MethodKind::Threeseq) {
            let three_seq = ThreeSeq::new(infile.as_ref());
            self.print("Starting 3Seq Analysis");
            let events = three_seq.execute()?;
            self.print("Finished 3Seq Analysis");
            results.dict[5].1 = events;
        }

        for (method, events) in results.dict.iter_mut() {
            match method {
                MethodKind::Bootscan => {
                    if let Some(b) = &bootscan {
                        *events = b.merge_breakpoints(accum.bootscan.clone());
                    }
                }
                MethodKind::Maxchi => *events = merge_breakpoints(accum.maxchi.clone()),
                MethodKind::Siscan => *events = merge_breakpoints(accum.siscan.clone()),
                MethodKind::Chimaera => *events = merge_breakpoints(accum.chimaera.clone()),
                MethodKind::Rdp => *events = merge_breakpoints(accum.rdp.clone()),
                _ => {}
            }
        }

        let _ = has_ref;
        Ok(results)
    }
}
