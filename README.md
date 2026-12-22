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
| MaxChi    | pure Rust      | includes the window-optimisation step, the [issue #122](https://github.com/PoonLab/OpenRDP/issues/122) bounds fix and two further fixes (see [MaxChi fixes](#maxchi-fixes)) |
| Chimaera  | pure Rust      | includes the same bounds fix |
| SiScan    | pure Rust      | UPGMA-based sister scanning with a randomised outgroup; exact null by default (see [SiScan: exact null](#siscan-exact-null-distribution)) |
| Bootscan  | pure Rust      | RECSCAN bootstrap scanning |
| GENECONV  | bundled binary | invoked as a subprocess |
| 3Seq      | bundled binary | invoked as a subprocess |

The methods operate on triplets of sequences (or one query sequence plus pairs
of reference sequences with `--ref`), and the resulting breakpoint intervals
are merged before output: overlapping or touching intervals for the same
recombinant and parent pair become one event that reports the smallest p-value
(GENECONV output is not merged; see
[Event merging fixes](#event-merging-fixes)).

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
        [--parity] [-q | --progress]
```

```console
$ openrdp reference/tests/test_neisseria.fasta -c reference/tests/test_cfg.ini
```

Supported method names: `geneconv bootscan maxchi siscan chimaera threeseq rdp`.
Configuration files use the same INI format as the Python implementation (see
[`default.ini`](default.ini)); passing `-c` is optional and defaults to the
built-in copy of `default.ini`.

| Flag | Effect |
|------|--------|
| `--parity` | SiScan uses the original 100-permutation Monte Carlo null instead of the exact null. Slower; reproduces the Python reference bit for bit. |
| `-q`, `--quiet` | Hide the progress display. |
| `--progress` | Show progress even when stderr is not a terminal (e.g. cluster job logs): one plain line every 30 s. |

Progress is reported on stderr (never stdout, so piping results is unaffected).
On a terminal you get a live line, e.g.

```
[openrdp] 25 sequences x 9000 columns
[openrdp] building UPGMA tree
scanning (maxchi, siscan, chimaera, rdp): 1531/2300 triplets (66.6%), 1s elapsed, ~0s left
[openrdp] triplet scan finished in 1s
```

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

SiScan is bit-identical to the reference only with `--parity`; the parity test
runs it in that mode. Its default exact null has no Python counterpart (see
below). On all three standard fixtures it makes the same calls as `--parity`.

The reference under `reference/openrdp/maxchi.py` carries the two MaxChi fixes
described below (marked `OpenRDP-Rust patch`), and the goldens were regenerated
from it, so parity is against the corrected algorithm. The only golden that
changed is `long_internal.csv`, which gains one MaxChi event (356–376) that the
bugged scan missed.

The reference also carries the event-merging fixes (`common.merge_breakpoints`
and `Bootscan.merge_breakpoints`, same marker). Regenerating the goldens after
that change left every golden file unchanged: the fixtures produce too few
events per recombinant/parent pair to trigger the bugs. The new merge is covered
by unit tests in `src/common.rs` and `src/methods/bootscan.rs`, and by a direct
Rust-vs-patched-Python comparison on the 15-sequence subset (see below).

That comparison also exposed a Rust-only porting bug, now fixed.
`identify_recombinant` picks the triplet member whose up/downstream distance
correlation is lowest. With two points per list Pearson's r is exactly ±1, and
`scipy.stats.pearsonr` returns it exactly, but the Rust port computed it in
floating point, e.g. -1.0000000000000002. When two members tied at -1, the
argmin broke the tie differently from Python and labelled a different
sequence as the recombinant. On the 15-sequence subset this affected 504 of
2,182 RDP events and 9 of 28 MaxChi events (same coordinates, different
recombinant/parent labels). `stats::pearson_r` now clips to [-1, 1] and rounds
the two-point case, as scipy does. The standard fixtures never hit the tie, so
their goldens are unaffected.

## SiScan: exact null distribution

SiScan asks, window by window, whether a sequence relationship (for example
"A and B share a base that C and D don't") appears more often than chance. To
define "chance", the original algorithm shuffles each alignment column, putting
the four bases in a random row order. It does this 100 times per window and
reports a z-score: (observed count − mean of the 100) / their standard
deviation.

Shuffling a column never changes *which* bases it contains, only their order.
So what a shuffled column can become depends only on its own composition:

* all four bases the same: always the same pattern;
* all four different: always the "all different" pattern;
* one base twice, two others once (e.g. `A A C G`): one of 6 patterns, each 1/6
  of the time;
* two pairs (`A A C C`): one of 3 patterns, 1/3 each;
* three plus one (`A A A C`): one of 4 patterns, 1/4 each.

Columns are shuffled independently, so a window's null mean and variance are
simple sums of those per-column probabilities. They can be written down exactly
from the observed column counts, with no random numbers at all. That is what
the default mode does. It computes exactly the quantity the 100 shuffles were
estimating.

* **Faster:** one pass over the counts instead of 100 shuffled copies of
  every window. SiScan goes from the slowest method to one of the fastest
  (see [Benchmark](#benchmark)).
* **More accurate:** 100 shuffles give a noisy estimate of the mean and,
  especially, the standard deviation, so z-scores near the significance
  threshold could flip with the seed. The exact null has no sampling noise. A
  test checks that the Monte Carlo z-scores converge to the exact ones as the
  number of shuffles grows.
* **Deterministic:** `-s/--seed` no longer affects SiScan in the default mode.
  It still affects `--parity` mode.
* **Edge case:** when the null has zero variance (e.g. a fully conserved
  window), the original divides by zero and gets NaN or ±inf. The exact mode
  reports z = 0.

`--parity` keeps the original Monte Carlo null for exact reproduction of the
Python output. It was also made about 25–30% faster by removing per-column
allocations: each shuffled column is classified directly instead of building
and re-scanning a shuffled copy of the window. It still draws the same random
numbers in the same order, so its output is unchanged. Its remaining cost is
dominated by generating those random numbers.

## MaxChi fixes

Two bugs, present in the Python reference as well, are fixed in both
implementations:

1. **Scan used the wrong alignment.** The chi-squared scan runs over
   polymorphic-site coordinates: its loop is bounded by the number of
   polymorphic sites, and positions are mapped back through `poly_sites`. But
   the windows were cut from the *full* sequences, so the scan only ever looked
   at the first `n_poly` columns of the alignment, mostly invariant ones.
   Windows are now cut from the polymorphic-site alignment.
2. **Unbounded starting window.** The window-optimisation step started from
   `peak ± win_size/2` without clamping to the alignment. For a peak within half
   a window of either end this produced a negative start (Rust: slice panic;
   Python: silent wrap-around to the end of the sequence) or an end past the
   last column. Both ends are now clamped.

Each fix has a regression test in `src/methods/maxchi.rs` that fails when that
fix is reverted.

## Event merging fixes

Each method's raw breakpoint intervals (except GENECONV's, which are reported
as the binary gives them) are grouped by recombinant and parent pair and then
merged, so `[1, 5]` and `[3, 7]` become `[1, 7]`. The merge had
two bugs, both inherited from the Python reference. They are fixed in both
implementations by a standard sort-and-sweep interval merge
(`common::merge_regions`, and `merge_regions` in `reference/openrdp/common.py`):

1. **Separate regions were dropped.** The shared `merge_breakpoints` (used by
   RDP, MaxChi, Chimaera, SiScan and 3Seq) removed items from the list it was
   iterating over. That included the region being processed, since a
   region always overlaps itself, so the loop skipped the next region. For three
   separate regions `[a, b, c]` it returned `[a, c]`. A merged region also kept
   the p-value of whichever region happened to sort first.
2. **Bootscan reported an absorbed region twice.** Bootscan has its own merge.
   When the sweep ran out of regions, it pushed the last region it had already
   absorbed back onto the list. That region was then emitted again as its own
   event: `[1, 10]` and `[5, 20]` gave `[1, 20]` plus a duplicate `[5, 20]`.
   Bootscan now uses the shared merge and keeps its `max_pvalue` filter.

Behaviour of the fixed merge:

* Regions that overlap or touch (next start ≤ current end) are merged.
  Contained regions are absorbed.
* **A merged region reports the smallest p-value** among the regions it
  absorbed. That is the strongest evidence for recombination in the region.
  For Bootscan the `max_pvalue` filter is applied to that value, so a merged
  region passes if any of its parts passed.
* Coordinates and p-values are compared as numbers. 3Seq reports both as text,
  and the old merge compared them as strings, where `"100" < "20"` and `"1e-05" > "0.5"`. The original text is
  still written to the output unchanged.

Effect on output (RDP, all events; RDP never produces overlapping regions for
the same triplet, so every raw event should survive):

| input | before | after |
|-------|-------:|------:|
| 15 sequences | 1,327 | 2,182 |
| 25 sequences | 7,392 | 12,270 |
| 50 sequences | 60,475 | 98,398 |
| 100 sequences | 616,749 | 1,031,806 |

About 40% of RDP events were being dropped. After the fix, the 100-sequence
output has exactly as many events as the raw scan produced, and no output file
checked contains overlapping intervals for the same recombinant and parents.
MaxChi emits at most one event per triplet and is unaffected. Bootscan output
on the 15-sequence subset is unchanged (its regions there never overlap within
a pair).

Cross-check against the patched Python reference, 15-sequence subset, methods
`rdp maxchi chimaera geneconv threeseq bootscan` with `default.ini`: both
produce the same 2,540 events, with identical methods, coordinates, labels and
order. Bootscan, GENECONV and 3Seq p-values are identical. RDP and MaxChi
p-values agree to within 3e-11 relative, the scipy/Boost last-digit difference
noted above. (Python: 5 min 21 s; Rust: 8 s.)

Tests: `merge_keeps_every_disjoint_region`,
`merge_overlap_touching_containment_and_min_p`,
`merge_compares_string_values_numerically` and
`merge_groups_by_recombinant_and_unordered_parents` in `src/common.rs`;
`merge_does_not_duplicate_absorbed_region` and `merge_filters_on_smallest_p` in
`src/methods/bootscan.rs`.

## Bootscan: per-triplet distance lookup

Bootscan builds, once, a bootstrap distance matrix for each window and
replicate, covering all n(n−1)/2 sequence pairs. For every triplet the old code
then read each of those matrices in full (converting it to f64) to use three
distances. The Python original also does this: it loads each window's whole
matrix from HDF5 for every triplet. So the work per triplet grew with *n*², and
the total with *n*⁵. On 296 sequences × 10,232 columns that meant an ETA of
about 112 h on 48 cores.

Distances are now stored per pair (`[pair][window][replicate]`): a triplet reads
three contiguous series. The matrices are also built in parallel; each window
seeds its own RNG, so the result does not depend on order. Output is
byte-identical (golden tests, plus direct comparison on 25 and 50 sequences).
The matrices still need (*L*/*s*)·*B*·n(n−1)/2 half-precision values, about
4.5 GB for that 296-sequence alignment. Numbers are in
[`benchmarking/README.md`](benchmarking/README.md#bootscan-per-triplet-lookup-before--after).

## Benchmark

Benchmarks, complexity notes and the scripts that reproduce them are in
[`benchmarking/README.md`](benchmarking/README.md). "Before" numbers are
measured against commit `9c89f90`, rebuilt from git, including a comparison
with the original, unpatched Python OpenRDP. Headlines (16 threads):

* Against the unpatched Python original on 15–25 sequences: 210–1,800× faster
  for each method, and 63,000× for SiScan (2 h → 0.11 s).
* The Rust port runs the standard test fixtures 160–730× faster than the
  patched Python reference.
* SiScan's exact null: 15 sequences 9.9 s → 0.089 s (111×), 25 sequences
  54.2 s → 0.35 s (156×), 100 sequences ~63 min → 24 s.
* RDP on 100 sequences: 281 s → 7.5 s. The time went into grouping raw events
  by linear search, which is now a hash map, and into unbuffered CSV writing.
* All four triplet methods (`rdp maxchi chimaera siscan`) on 100 sequences:
  over 65 min → 64 s.
* Bootscan: each triplet read every pair's bootstrap distances, so its cost
  grew with *n*⁵. 50 sequences 148 s → 2.1 s; 100 sequences ~80 min → 16 s.
  Output is unchanged.

## Repository layout

```
src/                Rust library and CLI
tests/parity.rs     Python-vs-Rust golden parity tests
tests/golden/       Golden CSVs generated from the Python reference
bench/              Golden generator and Rust-vs-Python benchmark
benchmarking/       Reproducible before/after benchmarks (see its README)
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
* Event merging differs from the original Python reference, which dropped
  about 40% of separate regions and duplicated some Bootscan events. Both are
  fixed here and in the bundled reference (see
  [Event merging fixes](#event-merging-fixes)). Results from the unpatched
  Python OpenRDP will therefore have fewer events.
* Known issues inherited from the Python reference and not yet changed:
  MaxChi records each window's chi-squared value at the window's right edge
  (`poly_sites[k + k2]`) rather than its centre, which may shift peaks by
  half a window; SiScan's randomised "outgroup" is one of the triplet's own
  rows, shuffled in place, rather than a separate sequence.

See the original [Python README history](README.md) and the RDP documentation
for method-specific notes.

## License

GPL-3.0-or-later (see [LICENSE](LICENSE)). GENECONV and 3Seq are bundled under
their own licenses (`reference/openrdp/bin/*/LICENSE.md`); both restrict
commercial use.

It is here that I should acknowledge that professor Simon Frost performed a similar conversion of this tool to Rust 2 months prior to this one. In his implementation, he implemented a 'clean room' rewrite of the tools we are bundling instead. This implementation can be found [here](https://github.com/sdwfrost/OpenRDP/commit/43bbffa3fa859c20f3c48b97540d9d73e49d2222). I chose not to take this approach as I do not believe there is such a thing as a clean room implementation with LLM written code. I entertained shipping the source code of GENECONV and 3Seq and using an FFI to call them directly, but (LLM-driven) analysis suggests the speed up would be marginal anyways.
