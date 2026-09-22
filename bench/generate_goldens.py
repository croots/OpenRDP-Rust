#!/usr/bin/env python3
"""Generate golden CSV outputs from the Python reference implementation.

Run from the repository root (inside the Nix dev shell):

    python3 bench/generate_goldens.py

The outputs are written to ``tests/golden/`` and consumed by the Rust
integration tests in ``tests/parity.rs``.
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "reference"))

import openrdp  # noqa: E402

GOLDEN = os.path.join(ROOT, "tests", "golden")

# name, infile, ref, cfg, methods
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
    ("hiv_internal", "reference/tests/CRF_07_test.fasta", None,
     "reference/tests/test_long.ini",
     ["rdp", "maxchi", "chimaera", "siscan"]),
    ("hiv_bootscan_ref", "reference/tests/CRF_07_test.fasta", "reference/tests/CRF_07_ref.fasta",
     "reference/tests/test_long.ini", ["bootscan"]),
    ("hiv_external", "reference/tests/CRF_07_test.fasta", None,
     "reference/tests/test_cfg.ini", ["geneconv", "threeseq"]),
]


def main():
    os.makedirs(GOLDEN, exist_ok=True)
    for name, infile, ref, cfg, methods in CASES:
        scanner = openrdp.Scanner(cfg=os.path.join(ROOT, cfg), methods=tuple(methods),
                                  verbose=False)
        results = scanner.run_scans(os.path.join(ROOT, infile),
                                    os.path.join(ROOT, ref) if ref else None)
        out = os.path.join(GOLDEN, name + ".csv")
        with open(out, "w") as handle:
            results.write(handle)
        events = sum(len(v) for v in results.dict.values())
        print(f"{name}: {events} events -> {os.path.relpath(out, ROOT)}")


if __name__ == "__main__":
    main()
