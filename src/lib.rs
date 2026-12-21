//! OpenRDP: a Rust reimplementation of the RDP recombination detection suite.

// Several algorithms are transliterated directly from array-oriented Python
// code, so index-based loops are intentional.
#![allow(clippy::needless_range_loop)]

pub mod common;
pub mod config;
pub mod methods;
pub mod paths;
pub mod progress;
pub mod pyfmt;
pub mod rng;
pub mod scanner;
pub mod stats;
