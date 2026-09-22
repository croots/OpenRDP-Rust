#!/usr/bin/env python3
"""Benchmark the Rust port against the Python reference implementation.

Run from the repository root inside the Nix dev shell:

    cargo build --release
    python3 bench/bench.py            # all cases
    python3 bench/bench.py --runs 3
    python3 bench/bench.py --only hiv

For every case the harness runs both implementations, compares their CSV
outputs (numeric tolerance on p-values) and reports the wall-clock speedup.
"""
import argparse
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# name, infile, reference, config, methods
CASES = [
    ("short_internal", "reference/tests/short.fasta", None,
     "reference/tests/test_short.ini",
     ["rdp", "maxchi", "chimaera", "siscan", "bootscan"]),
    ("short_ref_internal", "reference/tests/short.fasta", "reference/tests/short_ref.fasta",
     "reference/tests/test_short.ini",
     ["rdp", "maxchi", "chimaera", "siscan", "bootscan"]),
    ("long_internal", "reference/tests/long.fasta", None,
     "reference/tests/test_long.ini",
     ["rdp", "maxchi", "chimaera", "siscan"]),
    ("long_bootscan_ref", "reference/tests/long.fasta", "reference/tests/long_ref.fasta",
     "reference/tests/test_long.ini", ["bootscan"]),
    ("long_external", "reference/tests/long.fasta", None,
     "reference/tests/test_cfg.ini", ["geneconv", "threeseq"]),
    ("neisseria_internal", "reference/tests/test_neisseria.fasta", None,
     "reference/tests/test_cfg.ini",
     ["rdp", "maxchi", "chimaera", "siscan", "bootscan"]),
    ("hiv_internal", "reference/tests/CRF_07_test.fasta", None,
     "reference/tests/test_long.ini",
     ["rdp", "maxchi", "chimaera", "siscan"]),
    ("hiv_bootscan_ref", "reference/tests/CRF_07_test.fasta", "reference/tests/CRF_07_ref.fasta",
     "reference/tests/test_long.ini", ["bootscan"]),
    ("hiv_external", "reference/tests/CRF_07_test.fasta", None,
     "reference/tests/test_cfg.ini", ["geneconv", "threeseq"]),
]


def load_csv(path):
    rows = []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("Method,"):
                continue
            rows.append(line.split(","))
    return rows


def compare(golden, actual):
    if len(golden) != len(actual):
        return f"event count {len(actual)} != {len(golden)}"
    for i, (e, a) in enumerate(zip(golden, actual)):
        if e[:6] != a[:6]:
            return f"row {i}: {a[:6]} != {e[:6]}"
        try:
            ev, av = float(e[6]), float(a[6])
            if abs(ev - av) > 1e-9 * max(abs(ev), abs(av), 1e-30):
                return f"row {i}: pvalue {av} != {ev}"
        except ValueError:
            if e[6] != a[6]:
                return f"row {i}: pvalue {a[6]} != {e[6]}"
    return "OK"


def run_once(cmd):
    start = time.perf_counter()
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return time.perf_counter() - start


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--runs", type=int, default=1)
    parser.add_argument("--only", default=None, help="only run cases matching this substring")
    parser.add_argument("--rust", default=os.path.join(ROOT, "target", "release", "openrdp"))
    args = parser.parse_args()

    if not os.path.exists(args.rust):
        sys.exit(f"Rust binary not found at {args.rust}; run `cargo build --release` first")

    cases = CASES
    if args.only:
        cases = [c for c in cases if args.only in c[0]]

    tmp = "/tmp/opencode" if os.path.isdir("/tmp/opencode") else "/tmp"
    py_tmp = os.path.join(tmp, "bench_py.csv")
    rs_tmp = os.path.join(tmp, "bench_rs.csv")

    print(f"{'case':<24} {'methods':<28} {'python':>9} {'rust':>9} {'speedup':>8}  parity")
    print("-" * 90)

    for name, infile, ref, cfg, methods in cases:
        infile_abs = os.path.join(ROOT, infile)
        cfg_abs = os.path.join(ROOT, cfg)
        ref_abs = os.path.join(ROOT, ref) if ref else None

        py_cmd = [sys.executable, os.path.join(ROOT, "bench", "py_cli.py"), infile_abs,
                  "-c", cfg_abs, "-m", *methods, "-o", py_tmp]
        rs_cmd = [args.rust, infile_abs, "-c", cfg_abs, "-m", *methods, "-o", rs_tmp]
        if ref_abs:
            py_cmd += ["-r", ref_abs]
            rs_cmd += ["-r", ref_abs]

        py_times, rs_times = [], []
        for _ in range(args.runs):
            py_times.append(run_once(py_cmd))
            rs_times.append(run_once(rs_cmd))

        py_best = min(py_times)
        rs_best = min(rs_times)
        parity = compare(load_csv(py_tmp), load_csv(rs_tmp))
        speedup = py_best / rs_best if rs_best > 0 else float("inf")
        print(f"{name:<24} {','.join(methods):<28} {py_best:>8.3f}s {rs_best:>8.3f}s "
              f"{speedup:>7.1f}x  {parity}")


if __name__ == "__main__":
    main()
