#!/usr/bin/env python3
"""Command-line shim that exposes the Python reference via the same interface
as the Rust `openrdp` binary. Used by the benchmark harness.

    python3 bench/py_cli.py <infile> [-r REF] [-c CFG] [-m METHOD ...] [-o OUT]
"""
import argparse
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "reference"))

import openrdp  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description="An open source implementation of RDP5.")
    parser.add_argument("infile")
    parser.add_argument("-r", "--ref", default=None)
    parser.add_argument("-o", "--outfile", default=None)
    parser.add_argument("-c", "--cfg",
                        default=os.path.join(ROOT, "reference", "openrdp", "default.ini"))
    parser.add_argument("-m", "--methods", nargs="+", default=None)
    parser.add_argument("-v", "--verbose", action="store_true")
    parser.add_argument("-s", "--seed", type=int, default=None)
    parser.add_argument("-f", "--fail", type=int, default=None)
    args = parser.parse_args()

    methods = tuple(args.methods) if args.methods else tuple(openrdp.aliases.keys())
    scanner = openrdp.Scanner(cfg=args.cfg, methods=methods, verbose=args.verbose,
                              seed=args.seed, fail=args.fail)
    results = scanner.run_scans(args.infile, args.ref)
    print(results)
    if args.outfile and results:
        with open(args.outfile, "w") as handle:
            results.write(handle)


if __name__ == "__main__":
    main()
