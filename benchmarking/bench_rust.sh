#!/usr/bin/env bash
# Rust before/after benchmarks behind the README tables: the Rust port at
# ORIGINAL_REV ("old") against the current working tree ("new").
#
#   benchmarking/bench_rust.sh          # quick cases, a few minutes
#   benchmarking/bench_rust.sh --full   # adds the slow "old" runs (~10 min)
#
# Run from inside the Nix dev shell (needs cargo, hyperfine and, for the 3Seq
# case, the bundled binaries). Markdown tables from hyperfine are written to
# benchmarking/.cache/results/.
set -euo pipefail
source "$(dirname "$0")/common.sh"

full=0
[ "${1:-}" = "--full" ] && full=1

OLD="${OLD:-$("$BENCH_DIR/build_baseline.sh")}"
cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
NEW="${NEW:-$ROOT/target/release/openrdp}"
RESULTS="$CACHE/results"
mkdir -p "$RESULTS"

S15=$(subset 15)
S25=$(subset 25)
S50=$(subset 50)
S100=$SOURCE

# old/new <input> [flags...] -m <methods...>
# The input goes first: -m takes several values and would swallow it.
# Old builds have no -q; the progress display only appears on a terminal anyway.
old() { local input=$1; shift; echo "$OLD $input -o /dev/null $*"; }
new() { local input=$1; shift; echo "$NEW $input -q -o /dev/null $*"; }

section() { printf '\n=== %s ===\n' "$1"; }
bench() { # name runs [hyperfine -n/command pairs...]
    local name=$1 runs=$2
    shift 2
    hyperfine -N --runs "$runs" --export-markdown "$RESULTS/$name.md" "$@"
}

section "SiScan exact null (README: SiScan exact null: before / after)"
bench siscan_s15 3 \
    -n "old"            "$(old "$S15" -m siscan)" \
    -n "new --parity"   "$(new "$S15" --parity -m siscan)" \
    -n "new (exact)"    "$(new "$S15" -m siscan)"
if [ $full = 1 ]; then
    bench siscan_s25_slow 1 \
        -n "old"          "$(old "$S25" -m siscan)" \
        -n "new --parity" "$(new "$S25" --parity -m siscan)"
fi
bench siscan_s25_exact 5 -n "new (exact)" "$(new "$S25" -m siscan)"
bench siscan_s100_exact 1 -n "new (exact)" "$(new "$S100" -m siscan)"
bench internal_s15 3 \
    -n "old" "$(old "$S15" -m rdp maxchi chimaera siscan)" \
    -n "new" "$(new "$S15" -m rdp maxchi chimaera siscan)"

section "Event grouping and CSV output (README: Event merging and CSV output)"
# Written to a real file: unbuffered CSV writing was part of the cost.
if [ $full = 1 ]; then
    bench rdp_s100 1 \
        -n "old" "$OLD -m rdp -o $CACHE/rdp_old.csv $S100" \
        -n "new" "$NEW -q -m rdp -o $CACHE/rdp_new.csv $S100"
else
    bench rdp_s100 1 -n "new" "$NEW -q -m rdp -o $CACHE/rdp_new.csv $S100"
fi
for m in maxchi chimaera; do
    bench "${m}_s100" 1 -n "new" "$NEW -q -m $m -o $CACHE/${m}_new.csv $S100"
done

section "Bootscan per-triplet lookup (README: Bootscan per-triplet lookup)"
# Output is byte-identical; old cost grows with n^5, so s50 old is --full only.
if [ $full = 1 ]; then
    bench bootscan_s50 1 \
        -n "old" "$(old "$S50" -m bootscan)" \
        -n "new" "$(new "$S50" -m bootscan)"
else
    bench bootscan_s25 1 \
        -n "old" "$(old "$S25" -m bootscan)" \
        -n "new" "$(new "$S25" -m bootscan)"
fi
bench bootscan_s100 1 -n "new" "$(new "$S100" -m bootscan)"

section "Event counts before / after the fixes (README: Event merging fixes, MaxChi fixes)"
count() { # binary-with-flags method input
    local out="$CACHE/count.csv"
    $1 -m "$2" -o "$out" "$3" > /dev/null 2>&1
    echo $(($(wc -l < "$out") - 1))
}
printf '%-10s %-8s %10s %10s\n' input method old new
for input in S15 S25 S50; do
    for m in rdp maxchi bootscan; do
        [ "$m" = bootscan ] && [ "$input" != S15 ] && continue
        f=${!input}
        printf '%-10s %-8s %10s %10s\n' "${input,,}" "$m" "$(count "$OLD" "$m" "$f")" "$(count "$NEW -q" "$m" "$f")"
    done
done
if [ $full = 1 ]; then
    printf '%-10s %-8s %10s %10s\n' s100 rdp \
        "$(($(wc -l < "$CACHE/rdp_old.csv") - 1))" "$(($(wc -l < "$CACHE/rdp_new.csv") - 1))"
fi
rm -f "$CACHE"/inputs/*.frags "$CACHE"/inputs/*.sum

printf '\nhyperfine tables: %s\n' "$RESULTS"
