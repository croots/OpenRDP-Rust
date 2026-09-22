//! Command-line interface for OpenRDP.

use std::fs::File;
use std::path::PathBuf;

use anyhow::Result;
use clap::Parser;

use openrdp::scanner::{MethodKind, Scanner};

#[derive(Parser)]
#[command(name = "openrdp", about = "An open source implementation of RDP5.")]
struct Cli {
    /// File containing sequence alignment (FASTA or CLUSTAL) format
    infile: PathBuf,

    /// File containing parental reference sequence.
    #[arg(short = 'r', long = "ref")]
    ref_file: Option<PathBuf>,

    /// Path to write CSV output
    #[arg(short = 'o', long = "outfile")]
    outfile: Option<PathBuf>,

    /// Path to file that contains parameters. Defaults to default.ini.
    #[arg(short = 'c', long = "cfg")]
    cfg: Option<PathBuf>,

    /// Space-delimited list of recombination methods to run.
    #[arg(short = 'm', long = "methods", num_args = 1.., value_delimiter = ' ')]
    methods: Option<Vec<String>>,

    /// Show progress messages
    #[arg(short = 'v', long = "verbose")]
    verbose: bool,

    /// Set seed integer for siscan permutation. Defaults to 3
    #[arg(short = 's', long = "seed")]
    seed: Option<i64>,

    /// Number of times to try maximizing the Chi2 window. Defaults to 100
    #[arg(short = 'f', long = "fail")]
    fail: Option<usize>,
}

fn main() -> Result<()> {
    let cli = Cli::parse();

    let methods = match cli.methods {
        Some(names) => {
            let mut out = Vec::with_capacity(names.len());
            for name in names {
                match MethodKind::from_alias(&name) {
                    Some(m) => out.push(m),
                    None => {
                        eprintln!("Error: invalid method '{name}'");
                        std::process::exit(2);
                    }
                }
            }
            out
        }
        None => MethodKind::ALL.to_vec(),
    };

    let mut scanner = Scanner::new(
        cli.cfg.as_deref(),
        methods,
        cli.verbose,
        cli.seed.unwrap_or(3),
        cli.fail.unwrap_or(100),
    )?;

    let results = scanner.run_scans(&cli.infile, cli.ref_file.as_ref())?;
    println!("{}", results.display());

    if let Some(outfile) = &cli.outfile {
        let mut file = File::create(outfile)?;
        results.write_csv(&mut file)?;
    }

    Ok(())
}
