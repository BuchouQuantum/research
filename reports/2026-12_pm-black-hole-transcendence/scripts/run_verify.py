#!/usr/bin/env python3
"""Read-only verification driver for the Post-Minkowskian arithmetic monodromy and transcendence submission.

Runs both deterministic verification suites without modifying any source or certificate files:
  1. verify.py --check          : Recomputes all 203 Frobenius polynomials, Weil/Mazur/Q_2 checks,
                                  218/218 Greene cross-checks, 35-order cyclotomic resultants,
                                  5-velocity separation, p=11 banana recount, and byte-level
                                  SHA-256 replay of certificate.json & details.json.
  2. verify_full_hierarchy.py   : 5-suite hardened symbolic + arithmetic verification covering:
                                  [1/5] 4PM Landen, disc & Q_4PM>0, Nesterenko identities, CM gamma=3, Q_4PM(3);
                                  [2/5] 5PM-2SF Baikov map, n=0..2 ODE checks, rho=-1, eta=1, hidden 2SF involution;
                                  [3/5] Unified GSp_4 (1SF (7,17)/(7,97), 2SF (11,17)), p=17 hand-checks,
                                        and Banana V_ban(27) = e_sgn H^3(Xhat_27) at (11,19);
                                  [4/5] Apery K3 Gauss-Manin/Zeilberger/Velu, all-rational Hensel Theorem 6.3,
                                        p=31,53 checks, and 45/45 separation at p=43 for M_all=1309 & M=2,150,687;
                                  [5/5] Derived PF series, Sp_4/SO_3 orbit geometry, and both K3 Griffiths laws.

Usage:
    python3 -B scripts/run_verify.py
    python3 -B scripts/run_verify.py --suite frobenius
    python3 -B scripts/run_verify.py --suite hierarchy
    python3 -B scripts/run_verify.py --anc-4pm anc-4pm.m
"""

import argparse
import os
import subprocess
import sys
from pathlib import Path


def run_step(cmd, cwd):
    print(f"==> Running: {' '.join(cmd)}")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    proc = subprocess.run(cmd, cwd=str(cwd), env=env)
    if proc.returncode != 0:
        raise SystemExit(proc.returncode)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--suite",
        choices=("all", "frobenius", "hierarchy"),
        default="all",
        help="Select which verification suite(s) to run (default: all).",
    )
    parser.add_argument(
        "--anc-4pm",
        default=None,
        help="Optional path to external anc-4pm.m file from [DKLNP23] for Suite [1/5].",
    )
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    py = sys.executable

    if args.suite in ("all", "frobenius"):
        run_step([py, "-B", "verify.py", "--check"], here)
    if args.suite in ("all", "hierarchy"):
        cmd = [py, "-B", "verify_full_hierarchy.py"]
        if args.anc_4pm is not None:
            cmd.extend(["--anc-4pm", str(Path(args.anc_4pm).resolve())])
        run_step(cmd, here)

    print("\nALL SELECTED READ-ONLY VERIFICATION SUITES PASSED.")


if __name__ == "__main__":
    main()
