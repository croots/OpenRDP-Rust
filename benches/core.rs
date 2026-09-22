//! Micro-benchmarks for the core helpers and the full internal pipeline.
//!
//! Run with `cargo bench` (release mode is recommended).

use std::path::PathBuf;
use std::time::Instant;

use openrdp::common::{jc_distance, read_fasta_path};
use openrdp::scanner::{MethodKind, Scanner};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn bench<F: FnMut()>(name: &str, iters: u32, mut f: F) {
    f(); // warm up
    let start = Instant::now();
    for _ in 0..iters {
        f();
    }
    let elapsed = start.elapsed().as_secs_f64() * 1000.0 / iters as f64;
    println!("{name:<42} {elapsed:>10.3} ms/iter");
}

fn run_pipeline(infile: &str, reference: Option<&str>, cfg: &str, methods: &[MethodKind]) {
    let mut scanner = Scanner::new(
        Some(root().join(cfg).as_path()),
        methods.to_vec(),
        false,
        3,
        100,
    )
    .unwrap();
    scanner
        .run_scans(root().join(infile), reference.map(|r| root().join(r)))
        .unwrap();
}

fn main() {
    println!("openrdp micro-benchmarks");

    let (_, seqs) = read_fasta_path(root().join("reference/tests/long.fasta")).unwrap();
    let a = seqs[0].as_bytes().to_vec();
    let b = seqs[1].as_bytes().to_vec();
    bench("jc_distance (787 bp)", 200_000, || {
        std::hint::black_box(jc_distance(&a, &b));
    });

    let short_methods = [
        MethodKind::Rdp,
        MethodKind::Maxchi,
        MethodKind::Chimaera,
        MethodKind::Siscan,
        MethodKind::Bootscan,
    ];
    bench("pipeline short_internal", 200, || {
        run_pipeline(
            "reference/tests/short.fasta",
            None,
            "reference/tests/test_short.ini",
            &short_methods,
        );
    });

    let long_methods = [
        MethodKind::Rdp,
        MethodKind::Maxchi,
        MethodKind::Chimaera,
        MethodKind::Siscan,
    ];
    bench("pipeline long_internal", 20, || {
        run_pipeline(
            "reference/tests/long.fasta",
            None,
            "reference/tests/test_long.ini",
            &long_methods,
        );
    });

    bench("pipeline long_bootscan_ref", 10, || {
        run_pipeline(
            "reference/tests/long.fasta",
            Some("reference/tests/long_ref.fasta"),
            "reference/tests/test_long.ini",
            &[MethodKind::Bootscan],
        );
    });
}
