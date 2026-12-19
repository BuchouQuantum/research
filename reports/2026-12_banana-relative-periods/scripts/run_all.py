"""Run the verification from this folder and regenerate every text/CSV output.

Usage:
  python3 -B run_all.py                # run core 10 verification drivers + outputs
  python3 -B run_all.py --independent  # also run 4 standalone cross-check scripts
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
TASKS = {
    "picard_fuchs.py": "operators.txt",
    "coarea.py": "coarea.csv",
    "elliptic.py": "elliptic.txt",
    "cut_check.py": "cut_check.txt",
    "certificate.py": "certificate.txt",  # also generates frobenius.csv
    "five_loop_cert.py": "five_loop_cert.txt",
    "six_loop_cert.py": "six_loop_cert.txt",
    "dim_shift_4d.py": "dim_shift_4d.txt",
    "jet_determinants.py": "jet_determinants.txt",
    "verify_new_results.py": "verify_new_results.txt",
}

INDEPENDENT_SCRIPTS = [
    "independent/four/check_frobenius.py",
    "independent/physics/compare_prior.py",
    "independent/check_cuts.py",
    "independent/physics/check_low_moments.py",
]


def run(include_independent: bool = False):
    env = {**os.environ, "TMPDIR": str(ROOT)}
    for script, filename in TASKS.items():
        proc = subprocess.run([sys.executable, "-B", script],
                              cwd=ROOT, env=env, stdout=subprocess.PIPE, check=True)
        (ROOT / filename).write_bytes(proc.stdout)
        print(f"PASS  {script} -> {filename}", flush=True)
    print("PASS  frobenius.csv", flush=True)

    if include_independent:
        for rel in INDEPENDENT_SCRIPTS:
            subprocess.run([sys.executable, "-B", rel],
                           cwd=ROOT, env=env, check=True)
            print(f"PASS  {rel}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--independent", action="store_true",
                        help="also execute standalone cross-check scripts")
    args = parser.parse_args()
    run(include_independent=args.independent)
