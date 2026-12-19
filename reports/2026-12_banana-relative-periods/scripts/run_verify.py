"""Minimal reproducible verification entry point.

All certified mathematical outputs are deterministic (no Monte Carlo sampling;
SymPy's internal Cantor-Zassenhaus finite-field factorization may invoke RNG for
auxiliary splitting while returning unique exact factor degrees).
Dependencies: Python 3.9+, sympy, numpy, mpmath.

Usage:
  python3 -B scripts/run_verify.py --fast         # ~90s: exact algebraic & certificate checks
  python3 -B scripts/run_verify.py                # ~4.5m: all 10 core scripts (incl. 50-digit moments)
  python3 -B scripts/run_verify.py --independent  # ~5m: all 10 core + 4 standalone cross-checks
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys

EVIDENCE_DIR = Path(__file__).resolve().parent

FAST_SCRIPTS = [
    "picard_fuchs.py",
    "elliptic.py",
    "certificate.py",
    "five_loop_cert.py",
    "six_loop_cert.py",
    "jet_determinants.py",
    "verify_new_results.py",
    "independent/physics/compare_prior.py",
]


def run_fast() -> None:
    env = {**os.environ, "TMPDIR": str(EVIDENCE_DIR)}
    for rel in FAST_SCRIPTS:
        subprocess.run(
            [sys.executable, "-B", rel],
            cwd=EVIDENCE_DIR,
            env=env,
            stdout=subprocess.DEVNULL,
            check=True,
        )
        print(f"PASS  {rel}", flush=True)
    print("ALL FAST EXACT ALGEBRAIC & CERTIFICATE CHECKS PASSED.")


def main() -> None:
    if not __debug__:
        raise RuntimeError("Run without -O so all verification assertions remain active.")
    parser = argparse.ArgumentParser(description="Reproducible verification driver.")
    parser.add_argument(
        "--fast",
        action="store_true",
        help="run exact symbolic, finite-field certificate, jet-determinant, and prior-table checks (~90s)",
    )
    parser.add_argument(
        "--independent",
        action="store_true",
        help="run all 10 core scripts plus all 4 standalone cross-check scripts (~5m)",
    )
    args = parser.parse_args()

    if args.fast:
        run_fast()
        return

    cmd = [sys.executable, "-B", "run_all.py"]
    if args.independent:
        cmd.append("--independent")
    env = {**os.environ, "TMPDIR": str(EVIDENCE_DIR)}
    subprocess.run(cmd, cwd=EVIDENCE_DIR, env=env, check=True)


if __name__ == "__main__":
    main()
