#!/usr/bin/env bash
# Build the Rust port as it was at ORIGINAL_REV (default: the commit before the
# optimisations and fixes) into benchmarking/.cache/openrdp-<rev>.
#
#   benchmarking/build_baseline.sh            # ORIGINAL_REV
#   benchmarking/build_baseline.sh <rev>      # any other revision
set -euo pipefail
source "$(dirname "$0")/common.sh"
rev="${1:-$ORIGINAL_REV}"
bin="$CACHE/openrdp-$rev"
if [ -x "$bin" ]; then
    echo "$bin"
    exit 0
fi
src="$CACHE/src-$rev"
rm -rf "$src"
mkdir -p "$src"
git -C "$ROOT" archive "$rev" | tar -x -C "$src"
cargo build --release --quiet --manifest-path "$src/Cargo.toml" --target-dir "$CACHE/target-$rev" >&2
cp "$CACHE/target-$rev/release/openrdp" "$bin"
rm -rf "$src"
echo "$bin"
