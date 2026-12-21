#!/usr/bin/env python3
"""Benchmark the current Rust build against the *original* Python OpenRDP.

`bench/bench.py` compares against `reference/`, which now carries the
OpenRDP-Rust patches (MaxChi and event-merging fixes). This script instead
runs the unpatched Python reference as committed at ORIGINAL_REV (the commit
before those changes, see common.sh), so every speed-up and every change in
output is measured against the real original. It also runs the Rust port as
it was at that revision ("rust-old"), built by build_baseline.sh.

Run from the repository root inside the Nix dev shell:

    cargo build --release
    python3 benchmarking/bench_original.py
    python3 benchmarking/bench_original.py --only rdp --runs 3
    python3 benchmarking/bench_original.py --no-rust-baseline

Inputs are the first N sequences of reference/tests/rdp4/100recombs.fa. Keep
N small: the Python reference is single-threaded and SiScan is slow.

Outputs differ between implementations by design (bug fixes, exact SiScan
null), so the table reports event counts rather than parity. Rust-vs-patched-
Python parity is checked by `cargo test` and `bench/bench.py`.
"""
import argparse
import os
import subprocess
import sys
import tempfile
import time

BENCH = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(BENCH)
CACHE = os.path.join(BENCH, ".cache")
ORIGINAL_REV = os.environ.get("ORIGINAL_REV", "9c89f90")  # keep in sync with common.sh
SOURCE = os.path.join(ROOT, "reference", "tests", "rdp4", "100recombs.fa")
CFG = os.path.join(ROOT, "reference", "openrdp", "default.ini")

# name, number of sequences, methods, what the case measures
CASES = [
    ("siscan", 15, ["siscan"], "exact null"),
    ("rdp", 15, ["rdp"], "grouping, merge fix"),
    ("rdp", 25, ["rdp"], "grouping, merge fix"),
    ("maxchi", 15, ["maxchi"], "MaxChi fixes"),
    ("chimaera", 15, ["chimaera"], "unchanged (control)"),
    ("bootscan", 15, ["bootscan"], "merge fix"),
    ("threeseq", 15, ["threeseq"], "merge fix"),
]

PY_RUNNER = """
import sys
sys.path.insert(0, sys.argv[1])
import openrdp
s = openrdp.Scanner(cfg=sys.argv[2], methods=tuple(sys.argv[5].split(',')), verbose=False)
r = s.run_scans(sys.argv[3])
with open(sys.argv[4], 'w') as h:
    r.write(h)
"""


def subset(n):
    """First n sequences of 100recombs.fa, shared with bench_rust.sh."""
    os.makedirs(os.path.join(CACHE, "inputs"), exist_ok=True)
    path = os.path.join(CACHE, "inputs", f"s{n}.fa")
    if not os.path.exists(path):
        with open(SOURCE) as src, open(path, "w") as dst:
            seqs = 0
            for line in src:
                if line.startswith(">"):
                    seqs += 1
                    if seqs > n:
                        break
                dst.write(line)
    return path


def original_python(rev, workdir):
    """Extract reference/ at `rev` (the unpatched Python) into workdir."""
    dest = os.path.join(workdir, "original")
    os.makedirs(dest, exist_ok=True)
    archive = subprocess.run(["git", "-C", ROOT, "archive", rev, "reference"],
                             check=True, stdout=subprocess.PIPE).stdout
    subprocess.run(["tar", "-x", "-C", dest], input=archive, check=True)
    return os.path.join(dest, "reference")


def count_events(path):
    counts = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("Method,") or not line.strip():
                continue
            counts[line.split(",", 1)[0]] = counts.get(line.split(",", 1)[0], 0) + 1
    return sum(counts.values())


def timed(cmd, out, timeout):
    if os.path.exists(out):
        os.remove(out)
    start = time.perf_counter()
    try:
        proc = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                              timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, f"timeout ({timeout}s)"
    elapsed = time.perf_counter() - start
    if proc.returncode != 0:
        return elapsed, f"failed (exit {proc.returncode})"
    return elapsed, count_events(out) if os.path.exists(out) else "no output"


def quiet_flag(binary):
    """`-q` if the binary has it (older builds predate the progress display)."""
    help_text = subprocess.run([binary, "--help"], stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, text=True).stdout
    return ["-q"] if "--quiet" in help_text else []


def fmt_time(t):
    if t is None:
        return "-"
    return f"{t:.2f}s" if t < 120 else f"{t / 60:.1f}min"


def best(cmd, out, runs, timeout):
    times, result = [], None
    for _ in range(runs):
        t, result = timed(cmd, out, timeout)
        if not isinstance(result, int):
            return t, result
        times.append(t)
    return min(times), result


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", type=int, default=1, help="best of N runs (default 1)")
    ap.add_argument("--only", help="run only cases whose name contains this")
    ap.add_argument("--rev", default=ORIGINAL_REV,
                    help=f"git revision of the original Python (default {ORIGINAL_REV})")
    ap.add_argument("--rust", default=os.path.join(ROOT, "target", "release", "openrdp"))
    ap.add_argument("--rust-baseline",
                    help="older Rust binary (default: build_baseline.sh output for --rev)")
    ap.add_argument("--no-rust-baseline", action="store_true", help="skip the old Rust binary")
    ap.add_argument("--timeout", type=int, default=3600, help="per run, seconds")
    args = ap.parse_args()

    if not args.no_rust_baseline and not args.rust_baseline:
        args.rust_baseline = subprocess.run(
            [os.path.join(BENCH, "build_baseline.sh"), args.rev],
            check=True, stdout=subprocess.PIPE, text=True).stdout.strip()

    with tempfile.TemporaryDirectory(prefix="openrdp-bench-") as work:
        pyref = original_python(args.rev, work)
        impls = [("python", None)]
        if args.rust_baseline and not args.no_rust_baseline:
            impls.append(("rust-old", args.rust_baseline))
        impls.append(("rust", args.rust))

        header = f"{'case':<14}{'measures':<22}"
        for name, _ in impls:
            header += f"{name:>12}{'events':>9}"
        header += f"{'speed-up':>10}"
        print(header)
        print("-" * len(header))

        for name, n, methods, measures in CASES:
            label = f"{name} s{n}"
            if args.only and args.only not in label:
                continue
            infile = subset(n)
            row = f"{label:<14}{measures:<22}"
            times = {}
            for impl, binary in impls:
                out = os.path.join(work, f"{impl}.csv")
                if binary is None:
                    cmd = [sys.executable, "-c", PY_RUNNER, pyref, CFG, infile, out,
                           ",".join(methods)]
                else:
                    cmd = [binary, *quiet_flag(binary), "-c", CFG, "-m", *methods, "-o", out, infile]
                t, result = best(cmd, out, args.runs, args.timeout)
                if isinstance(result, int):
                    times[impl] = t
                row += f"{fmt_time(t):>12}{result if isinstance(result, int) else '':>9}"
                if not isinstance(result, int):
                    row += f"  [{impl}: {result}]"
            if "python" in times and "rust" in times and times["rust"] > 0:
                row += f"{times['python'] / times['rust']:>9.0f}x"
            print(row, flush=True)
        for leftover in os.listdir(os.path.join(CACHE, "inputs")):
            if leftover.endswith((".frags", ".sum")):
                os.remove(os.path.join(CACHE, "inputs", leftover))


if __name__ == "__main__":
    main()
