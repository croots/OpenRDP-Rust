# Shared settings for the benchmarking scripts (sourced, not run).

# Last commit before the SiScan / MaxChi / RDP / event-merging changes. "Before"
# numbers are measured against this revision, both its Python reference and its
# Rust port, so they stay meaningful after the changes are committed.
ORIGINAL_REV="${ORIGINAL_REV:-9c89f90}"

BENCH_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$BENCH_DIR")"
CACHE="$BENCH_DIR/.cache"
SOURCE="$ROOT/reference/tests/rdp4/100recombs.fa"

# First N sequences of 100recombs.fa (9000 columns), written once to the cache.
subset() {
    local n=$1 out="$CACHE/inputs/s$1.fa"
    if [ ! -s "$out" ]; then
        mkdir -p "$CACHE/inputs"
        awk -v n="$n" '/^>/ { if (++seqs > n) exit } { print }' "$SOURCE" > "$out"
    fi
    echo "$out"
}
