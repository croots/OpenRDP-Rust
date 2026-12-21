//! Command-line interface for OpenRDP.

use std::fs::File;
use std::io::{BufWriter, IsTerminal, Write};
use std::path::PathBuf;

use anyhow::Result;
use clap::Parser;

use openrdp::methods::siscan::NullModel;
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

    /// SiScan: use the original 100-permutation Monte Carlo null instead of the
    /// exact analytic null. Slow, but reproduces the Python reference bit for bit.
    #[arg(long = "parity")]
    parity: bool,

    /// Suppress the progress display on stderr (shown by default on a terminal).
    #[arg(short = 'q', long = "quiet", conflicts_with = "progress")]
    quiet: bool,

    /// Report progress even when stderr is not a terminal (e.g. cluster logs);
    /// a plain status line is written every 30 s.
    #[arg(long = "progress")]
    progress: bool,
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
    if cli.parity {
        scanner.siscan_null = NullModel::Permutation;
    }
    scanner.progress = cli.progress || (!cli.quiet && std::io::stderr().is_terminal());

    let results = scanner.run_scans(&cli.infile, cli.ref_file.as_ref())?;
    println!("{}", results.display());

    if let Some(outfile) = &cli.outfile {
        // Buffered: each row is several small writes, which unbuffered cost
        // one syscall apiece (seconds for large result sets).
        let mut file = BufWriter::new(File::create(outfile)?);
        results.write_csv(&mut file)?;
        file.flush()?;
    }

    Ok(())
}
