# OpenRDP (Rust)

A [Rust](https://www.rust-lang.org/) reimplementation of **OpenRDP**, an open
source implementation of the [RDP](http://web.cbio.uct.ac.za/~darren/rdp.html)
recombination detection suite.

RDP compares every sequence in a multiple alignment against every other
sequence, using a panel of detection methods. OpenRDP re-implements most of
those methods in a portable language and wraps the two third-party binaries
that are impractical to re-implement ([GENECONV](https://www.math.wustl.edu/~sawyer/geneconv/index.html)
and [3Seq](https://mol.ax/software/3seq/)).

The original Python implementation is preserved under [`reference/`](reference/)
and is used to generate golden outputs for parity testing and as the baseline
for the benchmark. This repository root is now a Rust crate.

NOTE: This is an LLM driven implementation. Efforts were made to ensure this a very close parity to OpenRDP by using the original OpenRDP outputs to test OpenRDP-Rust outputs, but I lack a deep understanding of the underlying algorithms to do an in depth audit. Contributions welcome, but understand that this software comes with no warranty.

## Methods

| Method    | Implementation | Notes |
|-----------|----------------|-------|
| RDP       | pure Rust      | sliding-window identity scan |
| MaxChi    | pure Rust      | includes the window-optimisation step and the [issue #122](https://github.com/PoonLab/OpenRDP/issues/122) bounds fix |
| Chimaera  | pure Rust      | includes the same bounds fix |
| SiScan    | pure Rust      | UPGMA-based sister scanning with a randomised outgroup |
| Bootscan  | pure Rust      | RECSCAN bootstrap scanning |
| GENECONV  | bundled binary | invoked as a subprocess |
| 3Seq      | bundled binary | invoked as a subprocess |

The methods operate on triplets of sequences (or one query sequence plus pairs
of reference sequences with `--ref`), and the resulting breakpoint intervals
are merged before output.

## Nix flake (recommended)

The repository ships a [Nix flake](flake.nix) that provides everything needed
to build and run both implementations on NixOS (and any system with flakes
enabled):

```console
nix develop                 # Rust toolchain + Python reference + patched binaries
nix build .#openrdp         # build the release binary
nix run .#openrdp -- --help # run it
nix flake check --no-build  # evaluate all outputs
```

Inside `nix develop` the Python reference can be exercised directly:

```console
cargo test                                  # Rust unit + parity tests
PYTHONPATH=reference python3 -m pytest reference/tests \
    --ignore=reference/tests/test_mpi.py    # Python reference tests
python3 bench/bench.py --runs 1             # Rust vs Python benchmark
```

The flake patches the bundled GENECONV/3Seq executables with `autoPatchelfHook`
and exposes them through `OPENRDP_3SEQ_BIN`, `OPENRDP_3SEQ_TABLE` and
`OPENRDP_GENECONV_BIN`. The Rust binary honours those variables and otherwise
falls back to `reference/openrdp/bin/`.

Without Nix, a recent stable Rust toolchain is sufficient for the pure-Rust
methods; GENECONV/3Seq must be placed in `reference/openrdp/bin/`.

## Usage

```console
openrdp <input FASTA> [-r <reference FASTA>] [-c <config.ini>]
        [-m <method> ...] [-o <output.csv>] [-v] [-s <seed>] [-f <fail>]
```

```console
$ openrdp reference/tests/test_neisseria.fasta -c reference/tests/test_cfg.ini
```

Supported method names: `geneconv bootscan maxchi siscan chimaera threeseq rdp`.
Configuration files use the same INI format as the Python implementation (see
[`default.ini`](default.ini)); passing `-c` is optional and defaults to the
built-in copy of `default.ini`.

## Testing and parity

Correctness is established at two levels:

* **Unit tests** transliterate the deterministic helpers from the Python test
  suite (FASTA parsing, Jukes-Cantor distances, UPGMA, triplet site filtering,
  contingency tables, window sizing, SiScan pattern counting, …).
* **Parity tests** (`tests/parity.rs`) run the full Rust pipeline on the standard
  fixtures and compare against golden CSV files produced by the Python
  reference (`bench/generate_goldens.py`). All events, coordinates, recombinant
  and parent labels match exactly; p-values are compared numerically.

To regenerate the goldens after intentional behaviour changes:

```console
python3 bench/generate_goldens.py
```

The stochastic methods (Bootscan, SiScan) reproduce Python exactly by
re-implementing numpy's legacy `RandomState` MT19937 stream and CPython's
`random` module, as well as numpy's pairwise summation. Bootscan output is
bit-identical to the reference; RDP p-values can differ from scipy's Boost-based
binomial survival function in the last few floating-point digits.

## Benchmark

`bench/bench.py` runs both implementations on the same inputs and reports
wall-clock time, speed-up and output parity. Representative results
(NixOS, release build, all cores via Rayon):

```
case                     methods                         python      rust  speedup  parity
------------------------------------------------------------------------------------------
short_internal           rdp,maxchi,chimaera,siscan,bootscan    2.052s    0.003s   728.0x  OK
long_internal            rdp,maxchi,chimaera,siscan      5.797s    0.021s   274.1x  OK
long_bootscan_ref        bootscan                       12.164s    0.047s   261.3x  OK
neisseria_internal       rdp,maxchi,chimaera,siscan,bootscan   23.749s    0.058s   408.5x  OK
hiv_internal             rdp,maxchi,chimaera,siscan     19.550s    0.123s   158.9x  OK
hiv_bootscan_ref         bootscan                       64.552s    0.367s   175.8x  OK
```

The GENECONV and 3Seq wrappers (2–8× faster than Python) are dominated by the
subprocess execution of the bundled binaries.

## Repository layout

```
src/                Rust library and CLI
tests/parity.rs     Python-vs-Rust golden parity tests
tests/golden/       Golden CSVs generated from the Python reference
bench/              Golden generator and Rust-vs-Python benchmark
reference/          The original Python implementation and its test suite
openrdp/bin (ref)   Bundled GENECONV / 3Seq binaries
default.ini         Default method configuration
flake.nix           Nix development shell, package and checks
```

## Caveats

OpenRDP is still under development and it is **not** a replacement for RDP.
Please verify any results before using them in research.

* We do not filter out false positives; a Bonferroni-style correction is applied.
* We do not use RDP's BURT hidden Markov model to refine breakpoints.
* The methods are adapted from the RDP4 documentation and sources but are not a
  one-to-one replica; some values differ.
* LARD, PhylPro and VISRD are not implemented.
* Changing window/step sizes can dramatically change results.

See the original [Python README history](README.md) and the RDP documentation
for method-specific notes.

## License

GPL-3.0-or-later (see [LICENSE](LICENSE)). GENECONV and 3Seq are bundled under
their own licenses (`reference/openrdp/bin/*/LICENSE.md`); both restrict
commercial use.

It is here that I should acknowledge that professor Simon Frost performed a similar conversion of this tool to Rust 2 months prior to this one. In his implementation, he implemented a 'clean room' rewrite of the tools we are bundling instead. This implementation can be found [here](https://github.com/sdwfrost/OpenRDP/commit/43bbffa3fa859c20f3c48b97540d9d73e49d2222). I chose not to take this approach as I do not believe there is such a thing as a clean room implementation with LLM written code. I entertained shipping the source code of GENECONV and 3Seq and using an FFI to call them directly, but (LLM-driven) analysis suggests the speed up would be marginal anyways.
