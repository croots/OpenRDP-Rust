# Benchmarking

Scripts that reproduce the before/after numbers in the main
[README](../README.md). "Before" always means commit `9c89f90` (`ORIGINAL_REV`
in [`common.sh`](common.sh)), the last commit before the SiScan exact null, the
MaxChi fixes, the event-grouping speed-up and the event-merging fixes. Both its
Python reference and its Rust port are rebuilt from git, so the comparison
stays valid after those changes are committed.

Everything runs inside the Nix dev shell, which provides cargo, Python with
numpy/scipy, hyperfine and the bundled GENECONV/3Seq binaries:

```console
nix develop
benchmarking/bench_original.py        # original Python vs old Rust vs new Rust
benchmarking/bench_rust.sh            # old Rust vs new Rust (README tables)
benchmarking/bench_rust.sh --full     # also the slow "old" runs
```

Run one benchmark at a time on an otherwise idle machine. The Rust port uses
all cores, so it slows down, and is slowed down by, anything else running.

## Inputs

Subsets of `reference/tests/rdp4/100recombs.fa` (100 sequences × 9000
columns): its first 15, 25 and 50 sequences, plus the full file. They are
generated on first use into `benchmarking/.cache/inputs/` (`s15.fa` etc.).
Work grows with the number of triplets, n(n−1)(n−2)/6: 455 for 15 sequences,
2,300 for 25, 19,600 for 50 and 161,700 for 100.

## Scripts

| script | what it does |
|--------|--------------|
| [`build_baseline.sh`](build_baseline.sh) `[rev]` | Builds the Rust port at `rev` (default `ORIGINAL_REV`) into `.cache/openrdp-<rev>` and prints the path. Cached after the first build. |
| [`bench_original.py`](bench_original.py) | Runs the **unpatched Python reference** at `ORIGINAL_REV` (extracted with `git archive`), the old Rust build and the current build on each case below. Reports wall time, event counts and the Python/new-Rust speed-up. Options: `--runs N` (best of N), `--only <text>`, `--rev`, `--no-rust-baseline`, `--timeout`. |
| [`bench_rust.sh`](bench_rust.sh) | `hyperfine` comparisons of the old and new Rust builds behind the README's *SiScan exact null* and *Event merging and CSV output* tables, then event counts before/after the fixes. Markdown tables go to `.cache/results/`. `--full` adds the old SiScan run on 25 sequences (~1.5 min) and the old RDP run on 100 sequences (~6 min). Override binaries with `OLD=… NEW=…`. |

The original Python is single-threaded and slow (SiScan in particular), which
is why `bench_original.py` stays at 15–25 sequences.

Outputs are not expected to match across implementations: the fixes change
which events are reported, and SiScan's exact null differs from the
100-permutation Monte Carlo null. The scripts therefore report event counts.
Parity between the Rust port and the *patched* Python reference is checked by
`cargo test` (golden files) and `bench/bench.py`.

## Complexity

Symbols: *n* sequences, *L* alignment columns, *P* polymorphic and *I*
informative sites in a triplet (*I* ≤ *P* ≤ *L*), *w* window and *s* step size,
*R* SiScan permutations (100), *B* Bootscan replicates (100), *F* MaxChi /
Chimaera window-optimisation attempts (`-f`, 100), *E* raw events, *G*
(recombinant, parents) groups, *g* events in one group.

Every internal method except Bootscan's setup runs once per triplet, and there
are n(n−1)(n−2)/6 triplets. **Doubling the number of sequences multiplies run
time by about 8**, whatever the method. That is why benchmarks use subsets, and
why Python times for 100 sequences are extrapolated from them: 100 sequences
have 161,700 triplets, 355× as many as 15.

| stage | work per triplet | total | notes |
|-------|------------------|-------|-------|
| triplet setup | O(*L*) | O(*n*³*L*) | finds polymorphic/informative columns |
| RDP | O(*I·w* + *L*) | O(*n*³(*I·w* + *L*)) | identity in each sliding window, then a binomial test per region |
| MaxChi | O(*P·w* + *F·w* + *L*) | O(*n*³(*P·w* + *F·w* + *L*)) | 2×2 χ² per window for 3 pairs, then window optimisation |
| Chimaera | O(*I·w* + *F·w* + *L*) | O(*n*³(*I·w* + *F·w* + *L*)) | 2×3 χ² per window for 3 orientations |
| SiScan, Monte Carlo null (before, `--parity`) | O((*L*/*s*)·*R*·*w*) | O(*n*³(*L*/*s*)*R·w*) | *R* shuffles and re-counts per window |
| SiScan, exact null (default) | O((*L*/*s*)·*w*) | O(*n*³(*L*/*s*)*w*) | one count per window plus a fixed 15×15 table lookup; the factor *R* is gone |
| Bootscan | O((*L*/*s*)·*B*) | O((*L*/*s*)·*B*·*n*²·*w*) once, + O(*n*³(*L*/*s*)*B*) | bootstrap distance matrices are built once and shared by all triplets |
| GENECONV, 3Seq | — | external binaries | run once on the whole alignment |
| grouping raw events, before (Rust only) | — | O(*E·G*) | linear search for each event's group; ~270 s for RDP on 100 sequences |
| grouping raw events, now (and Python) | — | O(*E* log *E*) | sort, then a hash map (Python: a dict) |
| merging one group, original | — | O(*g*³) worst case | list copy and `remove` inside a loop; *g* is small (≤ 29 on 50 sequences) |
| merging one group, now | — | O(*g* log *g*) | sort and sweep |

Notes:

* The exact null removes the factor *R* = 100 from SiScan's scan. The measured
  gain (139–164×) is larger than 100× because each Monte Carlo replicate also
  drew random numbers and shuffled columns.
* The grouping slowdown was introduced by the Rust port. The Python reference
  always used a dict, so its merge was never the bottleneck.
* The merge fixes change which events are kept, not the complexity class that
  matters: merging is negligible next to the scan.
* RDP and MaxChi recompute each window from scratch (the *·w* factors). A
  running sum would remove that factor from RDP. It has not been done, because
  RDP already finishes 100 sequences in about 7 s.

## Results

AMD Ryzen 7 9800X3D (8 cores / 16 threads), NixOS, release build.

### Original Python vs Rust (`bench_original.py`)

*Pending: to be filled in from a full `bench_original.py` run.*

### SiScan exact null: before / after

Rust at `9c89f90` ("before") vs now, on the s15, s25 and full inputs, output
to `/dev/null`. Measured with `hyperfine -N` (3 runs for s15, 1 for the slow
s25 runs, 5 for the fast ones). Reproduce with `bench_rust.sh --full`.

| input | triplets | before | after, `--parity` | after, default (exact) |
|-------|---------:|-------:|------------------:|-----------------------:|
| 15 seqs, `-m siscan` | 455 | 10.31 s | 7.32 s | **0.063 s** (164×) |
| 25 seqs, `-m siscan` | 2,300 | 51.9 s | 38.6 s | **0.37 s** (139×) |
| 100 seqs, `-m siscan` | 161,700 | ~61 min\* | ~45 min\* | **25.4 s** |
| 15 seqs, `-m rdp maxchi chimaera siscan` | 455 | 9.73 s | — | **0.19 s** (52×) |

\* Extrapolated from the 25-sequence per-triplet rate (runtime is linear in the
number of triplets); not run in full.

### Event grouping and CSV output: before / after

After the triplet scan, raw events are grouped by recombinant and parent pair
before overlapping intervals are merged. The grouping found each event's group
by linear search over every group seen so far, which is quadratic in practice
(the Python reference uses a dict). RDP produces about a million raw events for 100
sequences, so its scan took 6 s and the merge about 270 s. Grouping now uses a
hash map that keeps first-seen order, so output is unchanged. Bootscan's merge
had the same lookup and uses the same helper. Separately, the `-o` CSV was
written without buffering (one syscall per field); it is now buffered.

Full 100-sequence alignment, wall time (reproduce with `bench_rust.sh --full`):

| `-m` | before | after |
|------|-------:|------:|
| `rdp` | 339 s | **7.2 s** (47×)† |
| `maxchi` | — | 17.8 s |
| `chimaera` | — | 14.2 s |
| `siscan` | ~61 min\* | 25.4 s |
| `rdp maxchi chimaera siscan` | > 65 min\* | **64 s** |

\* Not run in full: SiScan extrapolated as above, plus the measured RDP time.
† 7.3 s after the event-merging fix, which writes 1,031,806 events instead of
616,749.

Measured before the event-merging fix, the RDP CSV (616,749 events) was
byte-identical before and after this speed-up, as was Bootscan output on the
15-sequence subset. Peak memory for RDP on 100 sequences is about 850 MB (was
1.08 GB), almost all of it the raw events.

### Rust vs the patched Python reference (`bench/bench.py`)

`bench/bench.py` runs both implementations on the same inputs and reports
wall-clock time, speed-up and output parity on the standard test fixtures.
These results were recorded before the changes above (NixOS, release build,
all cores via Rayon):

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
