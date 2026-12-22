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
time by about 8**, whatever the method. (Before the Bootscan fix below,
Bootscan's per-triplet work also grew with *n*², so doubling multiplied it by
about 32.) That is why benchmarks use subsets, and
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
| Bootscan, before (and Python) | O((*L*/*s*)·*B*·*n*²) | O(*n*⁵(*L*/*s*)*B*) | every window's full distance matrix was read (Rust: converted to f64) to use 3 entries |
| Bootscan, now | O((*L*/*s*)·*B*) | O((*L*/*s*)·*B*·*n*²·*w*) once, + O(*n*³(*L*/*s*)*B*) | bootstrap distance matrices are built once, in parallel, and shared by all triplets |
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

The unpatched Python OpenRDP at `9c89f90` against the Rust port at `9c89f90`
("rust-old", rebuilt from git) and the current Rust. Inputs are the first 15 or
25 sequences of `100recombs.fa` (9,000 columns), with `default.ini`. One run
each, 6-hour timeout. Speed-up is Python ÷ current Rust. Reproduce with
`python3 benchmarking/bench_original.py --timeout 21600`.

| case | measures | Python | events | rust-old | events | rust | events | speed-up |
|------|----------|-------:|-------:|---------:|-------:|-----:|-------:|---------:|
| siscan s15 | exact null | 120.7 min | 0 | 11.09 s | 0 | 0.11 s | 0 | 63,303× |
| rdp s15 | grouping, merge fix | 18.09 s | 1,272 | 0.03 s | 1,327 | 0.02 s | 2,182 | 1,044× |
| rdp s25 | grouping, merge fix | 95.80 s | 7,110 | 0.16 s | 7,392 | 0.12 s | 12,270 | 831× |
| maxchi s15 | MaxChi fixes | 2.0 min | 0 | 0.06 s | 0 | 0.07 s | 28 | 1,826× |
| chimaera s15 | unchanged (control) | 83.00 s | 0 | 0.07 s | 0 | 0.06 s | 0 | 1,289× |
| bootscan s15 | merge fix, per-triplet lookup | 2.2 min | 298 | 1.12 s | 298 | 0.17 s | 298 | 780× |
| threeseq s15 | merge fix | 13.28 s | 13 | 0.06 s | 13 | 0.06 s | 13 | 209× |

Notes:

* Event counts differ on purpose. Python and rust-old share the original merge
  bug, which drops separate regions; the current Rust keeps them (see
  "Event merging fixes" in the main README). The MaxChi fixes let MaxChi report
  events at all. Python RDP and rust-old also differ (1,272 against 1,327 events):
  rust-old had a Pearson tie-break bug that mislabelled some recombinants,
  since fixed (see "Testing and parity" in the main README).
* The SiScan speed-up combines the port (Python → rust-old, ~650×) with the
  exact null (rust-old → rust, ~100×).
* The current-Rust Bootscan time includes the per-triplet lookup fix
  (`341d20f`). At 15 sequences most of Bootscan's time is building the distance
  matrices, so the gain over rust-old is 6.6×; it grows with *n*.
* At 15 sequences the Rust times are close to process start-up, so the
  speed-ups for the fast methods understate the gap on real inputs. Python
  runs at about 40 ms per triplet for RDP, about 1.8 h for 100 sequences.

### SiScan exact null: before / after

Rust at `9c89f90` ("before") vs now, on the s15, s25 and full inputs, output
to `/dev/null`. Measured with `hyperfine -N` (3 runs for s15, 1 for the slow
s25 runs, 5 for the fast ones). Reproduce with `bench_rust.sh --full`.

| input | triplets | before | after, `--parity` | after, default (exact) |
|-------|---------:|-------:|------------------:|-----------------------:|
| 15 seqs, `-m siscan` | 455 | 9.87 s | 8.04 s | **0.089 s** (111×) |
| 25 seqs, `-m siscan` | 2,300 | 54.2 s | 38.4 s | **0.35 s** (156×) |
| 100 seqs, `-m siscan` | 161,700 | ~63 min\* | ~45 min\* | **23.9 s** |
| 15 seqs, `-m rdp maxchi chimaera siscan` | 455 | 9.70 s | — | **0.17 s** (56×) |

\* Extrapolated from the 25-sequence per-triplet rate (runtime is linear in the
number of triplets); not run in full.

### Bootscan per-triplet lookup: before / after

Bootscan builds, once, a bootstrap distance matrix for every window and
replicate: all n(n−1)/2 pairwise distances. For each triplet, the old code
then converted every one of those matrices to f64 to read the three distances
it needed. The Python original does the same, loading each window's full
matrix from HDF5 for every triplet. Per triplet that was (*L*/*s*)·*B*·n(n−1)/2
values: 500 windows × 100 replicates × 4,950 pairs ≈ 250 million on 100
sequences. Distances are now stored per pair (`[pair][window][replicate]`), so
a triplet reads three contiguous series, and the matrices are built in parallel.
Output is byte-identical (checked on s25, s50 and the golden fixtures).

The cost grew with *n*⁵, so it only became dominant on larger inputs. On a
296-sequence × 10,232-column alignment (4,278,680 triplets), a user measured
an ETA of about 112 h on 48 cores.

Wall time, `-m bootscan` (reproduce with `bench_rust.sh --full`):

| input | triplets | before | after |
|-------|---------:|-------:|------:|
| 25 seqs | 2,300 | 6.3 s | **0.44 s** (14×) |
| 50 seqs | 19,600 | 148 s | **2.1 s** (70×) |
| 100 seqs | 161,700 | ~80 min\* | **15.9 s** |

\* Not run: extrapolated from 50 sequences (×8 triplets, ×4 pairs).

Memory: the matrices hold (*L*/*s*)·*B*·n(n−1)/2 half-precision values, as
before. That is about 0.5 GB for 100 sequences and about 4.5 GB for 296
sequences × 10,232 columns.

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
| `rdp` | 281 s | **7.5 s** (38×)† |
| `maxchi` | — | 17.2 s |
| `chimaera` | — | 14.4 s |
| `siscan` | ~63 min\* | 23.9 s |
| `rdp maxchi chimaera siscan` | > 65 min\* | **~63 s**‡ |

\* Not run in full: SiScan extrapolated as above, plus the measured RDP time.
† "After" includes the event-merging fix, so it writes 1,031,806 events
against 616,749 before; it is still 38× faster. Before that fix it was 7.2 s
(47×, against 339 s in an earlier run).
‡ Sum of the four single-method runs; a combined run measured 64 s.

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
