//! Resolution of the bundled third-party binaries (GENECONV and 3Seq).

use std::path::PathBuf;

/// The crate root at compile time.
pub fn manifest_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

/// Default location of the bundled binaries inside the repository.
pub fn bin_dir() -> PathBuf {
    manifest_dir().join("reference").join("openrdp").join("bin")
}

fn env_or(var: &str, fallback: PathBuf) -> PathBuf {
    match std::env::var_os(var) {
        Some(v) => PathBuf::from(v),
        None => fallback,
    }
}

/// Path to the 3Seq executable.
pub fn three_seq_bin() -> PathBuf {
    env_or("OPENRDP_3SEQ_BIN", bin_dir().join("3Seq").join("3seq.Unix"))
}

/// Path to the 3Seq p-value table.
pub fn three_seq_table() -> PathBuf {
    env_or(
        "OPENRDP_3SEQ_TABLE",
        bin_dir().join("3Seq").join("myPvalueTable"),
    )
}

/// Path to the GENECONV executable.
pub fn geneconv_bin() -> PathBuf {
    env_or(
        "OPENRDP_GENECONV_BIN",
        bin_dir().join("GENECONV").join("geneconv.Unix"),
    )
}
