#!/usr/bin/env python3
"""Build or replay all integer certificates. Run with python3 -B verify.py."""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("Verification requires assertions. Remove -O or PYTHONOPTIMIZE.")

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import gcd, lcm
from pathlib import Path

import sympy as sp
from classes import congruences
from local_tests import invariants, galois
from models import algebra, direct_checks, check_period, banana
from ratios import T, ORDERS, internal, separation
from traces import compute, parameters

ROOT = Path(__file__).resolve().parent
FAMILIES = ("1SF", "2SF")
SAMPLE = tuple(map(Fraction, "1/2 1/3 2/3 1/4 3/4 2/5 3/5 1/5 4/5".split()))
PRIMES = tuple(map(int, sp.primerange(2, 54)))
HALF = SAMPLE[0]


def label(x, family, p):
    return f"{x} {family} p={p}"


def polynomial(p, a, b):
    d = invariants(p, a, b)
    f = tuple(d["P"])
    assert bool(sp.Poly.from_list(f, T, domain=sp.ZZ).is_irreducible) == d["Q_irreducible"]
    assert d["D"]*d["N"]  # all actual rows are separable
    return {**d, **internal(f, p**3)}


def exact_parameters(x):
    assert 0 < x < 1
    gamma, speed = (x+1/x)/2, (1-x*x)/(1+x*x)
    assert gamma**2*(1-speed**2) == 1
    z = -(gamma**2-1)/1024
    w = z/(1+1024*z)**2
    W = -16*x*x*(1-x*x)**2/(1-6*x*x+x**4)**2
    assert 4096*w == W
    return {k: str(v) for k, v in dict(x=x, gamma=gamma, v_over_c=speed, t=x**4,
                                      z=z, w=w, W=W, twist=1+1024*z).items()}


def excluded(x, p, family):
    if p == 2:
        return "characteristic 2"
    if x.denominator % p == 0:
        return "x pole"
    if x.numerator % p == 0:
        return "x zero"
    if family == "1SF":
        return "t=1"
    if (x.numerator**2-x.denominator**2) % p == 0:
        return "W=0"
    if (x.numerator**2+x.denominator**2) % p == 0:
        return "W=1"
    assert not parameters(x, p)[2]
    return "W pole (excluded chart)"


def row(x, family, p):
    t, W, unit = parameters(x, p)
    arg = t if family == "1SF" else W
    if arg is None:
        return None
    u, v, b = compute(p, family, arg, unit if family == "2SF" else 1)
    a = u["trace"]
    info = dict(x=str(x), family=family, argument=arg, Fp=u, Fp2=v,
                period_mod_p=check_period(p, family, arg, u), **polynomial(p, a, b))
    if family == "2SF":
        info["twist_unit"] = unit
        h = u["hadamard"]
        info["untwisted_P"] = [1, -h, b, -h*p**3, p**6]
        # Twisting replaces f(X) with f(-X), hence preserves all internal tests.
        assert info["untwisted_P"] == [c*u["twist"]**j for j, c in enumerate(info["P"])]
    return info


def summarize(rows):
    out = {}
    for family in FAMILIES:
        data = [d for d in rows if d["family"] == family]
        exceptional = [dict(x=d["x"], p=d["p"], P=d["P"], ratios=d["ratios_ij_hits"],
                            squares=d["alpha_squared_over_r_hits"])
                       for d in data if not d["power_regular"]]
        out[family] = dict(
            good=len(data), Weil=sum(d["Weil"] for d in data),
            Mazur=sum(d["Mazur"] for d in data),
            Q2_irreducible=sum(d["Q2_irreducible"] for d in data),
            Q2_has_root=sum(d["Q2_has_root"] for d in data),
            empty_mod_4096=sum(d["lifts"]["obstruction_at_12"] for d in data),
            first_empty=dict(Counter(str(d["lifts"]["first_empty"])
                                     for d in data if d["Q2_irreducible"])),
            global_types=dict(Counter(("irreducible " if d["Q_irreducible"] else "reducible ")+
                                      d["Galois"] for d in data)),
            power_regular=len(data)-len(exceptional), exceptions=exceptional,
            alpha_squared_regular=sum(not d["alpha_squared_over_r_hits"] for d in data))
    out["1SF"]["Greene_equals_Legendre"] = 2*out["1SF"]["good"]
    return out


def strong_comparison(A, B):
    result = separation(A, B, independent=True)
    assert result["all_35_gcd_one"]
    return result


def same_speed_result(A, B):
    d = strong_comparison(A, B)
    assert d["resultant"] == d["resultant"][::-1]
    d["primitive_half"] = [c//d["content"] for c in d["resultant"][:9]]
    return d


def sequence(m, shifts, base):
    p = 43
    xs = [Fraction(1, 2+k*m) for k in shifts]
    assert len(set(xs)) == 5 and xs[0] == HALF
    rows = {}
    for x in xs:
        assert gcd(x.denominator, m) == 1 and (2*x.numerator-x.denominator) % m == 0
        for s in FAMILIES:
            for q, b in base[s].items():
                if m % q == 0:
                    assert parameters(x, q) == parameters(HALF, q)
                    assert row(x, s, q)["P"] == b["P"]
            k = row(x, s, p)
            assert k and k["power_regular"]
            rows[label(x, s, p)] = k
    cert = []
    groups = Counter()
    for (i, A), (j, B) in combinations(rows.items(), 2):
        group = A["family"] if A["family"] == B["family"] else "cross"
        groups[group] += 1
        cert.append(dict(left=i, right=j, **strong_comparison(A, B)))
    assert groups == {"1SF": 10, "2SF": 10, "cross": 25}
    summary = dict(M=m, residue=pow(2, -1, m), p=p, x=list(map(str, xs)),
                   certified_pairs=dict(groups), polynomials={i: r["P"] for i, r in rows.items()})
    return summary, dict(rows=rows, comparisons=cert)


def build(csv_path):
    # Synthetic checks for group types that need not arise in the sample.
    assert galois(-1, 1, 5, 5) == (True, "C4")   # Phi_5
    assert galois(0, 1, 8, 4) == (True, "V4")    # Phi_8
    assert internal((1, 1, 1, 1, 1), 1)["ratios_ij_hits"] == [5]
    identities = algebra()
    sizes = direct_checks()
    rows, skips = {}, {}
    base = {s: {} for s in FAMILIES}
    for x in SAMPLE:
        for s in FAMILIES:
            for p in PRIMES:
                key = label(x, s, p)
                k = row(x, s, p)
                if k:
                    rows[key] = k
                    if x == HALF:
                        base[s][p] = k
                else:
                    skips[key] = excluded(x, p, s)
    assert len(rows)+len(skips) == len(SAMPLE)*2*len(PRIMES)
    assert len(rows) == 203
    assert all(k["power_regular"] for family in base.values() for k in family.values())
    assert base["1SF"][17]["lifts"]["counts"][11:13] == [[512, 8192], [0, 0]]
    classes = congruences(base)
    same, raw = {}, {}
    for p in (11, 13, 17, 23):
        A, B = (base[s][p] for s in FAMILIES)
        same[str(p)] = same_speed_result(A, B)
        raw[str(p)] = same_speed_result(A, dict(p=p, P=B["untwisted_P"]))
        assert list(raw[str(p)]["resultant"]) == [
            c*B["Fp"]["twist"]**j for j, c in enumerate(same[str(p)]["resultant"])]
    m = classes["disjoint"]["joint"]["M"]
    intersection = lcm(*(classes["disjoint"][s]["M"] for s in FAMILIES))
    assert intersection == 1309 and not intersection % m
    all_m = lcm(*(v["M"] for c in classes.values() for v in c.values()))
    seq, seq_detail = sequence(m, (0, 1, 2, 4, 6), base)
    extra, extra_detail = sequence(all_m, (0, 1, 2, 3, 5), base)
    data = banana(csv_path)
    B = polynomial(data["p"], data["a"], data["b"])
    assert B["P"][-2:] == [data["c1"], data["c0"]] and B["D"] == data["D"]
    banana_comparisons = {s: strong_comparison(base[s][11], B) for s in FAMILIES}
    half_table = {s: {str(p): {k: r[k] for k in ("argument", "P", "D", "N", "Q_irreducible",
                   "Galois", "Q2_irreducible", "Q2_has_root", "power_regular", "untwisted_P")
                   if k in r} for p, r in fam.items()} for s, fam in base.items()}
    summary = dict(
        version=1, convention="Descending det(T-F), r=p^3. 2SF includes chi(1+1024*z).",
        resultant="Res_Y(P_right(Y), P_left(TY)), leading and constant coefficient p^24.",
        identities=identities, cyclotomic_orders={str(d): v for d, v in ORDERS.items()},
        direct_check_field_sizes=sizes, primes=PRIMES,
        parameters=[exact_parameters(x) for x in SAMPLE], statistics=summarize(rows.values()),
        excluded_by_reason=dict(Counter(skips.values())), x_half=half_table,
        congruences=classes, joint_intersection=dict(M=intersection, residue=pow(2, -1, intersection)),
        same_velocity=same, same_velocity_untwisted=raw, sequence=seq,
        sequence_all_variants=extra, banana=dict(source="code/banana_verification/frobenius.csv",
        row=data, independent_recount=True, P=B["P"], comparisons=banana_comparisons))
    details = dict(rows=rows, exclusions=skips, sequence=seq_detail,
                   sequence_all_variants=extra_detail, banana=B)
    return summary, details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--banana-csv", type=Path, help="Read and compare the original CSV row")
    parser.add_argument("--check", action="store_true", help="Recompute and compare, write nothing")
    args = parser.parse_args()
    summary, details = build(args.banana_csv)
    blob = (json.dumps(details, ensure_ascii=False, sort_keys=True, separators=(",", ":"))+"\n").encode()
    summary["details_sha256"] = sha256(blob).hexdigest()
    short = (json.dumps(summary, indent=2, ensure_ascii=False, sort_keys=True)+"\n").encode()
    for name, payload in [("details.json", blob), ("certificate.json", short)]:
        path = ROOT/name
        if args.check:
            if path.read_bytes() != payload:
                raise RuntimeError(f"Replay mismatch in {name}")
        else:
            path.write_bytes(payload)
    print(json.dumps(summary["statistics"], indent=2))
    print("Orders", ORDERS)
    for mode, classes in summary["congruences"].items():
        for s, k in classes.items():
            print(mode, s, "M", k["M"], "x0", k["residue"], "primes", k["primes"])
            for family, w in k["witnesses"].items():
                print(family, w["quartic_prime"], w["P"], w["auxiliary_prime"], w["auxiliary_P"])
    for key in ("sequence", "sequence_all_variants"):
        z = summary[key]
        print(key, z["x"], "p", z["p"], z["certified_pairs"])
    print("Same velocity p=11,13,17,23 and banana t=27 p=11 verified.")
    print("CSV row matched." if args.banana_csv else "Embedded CSV row recounted.")
    print("PASS", "replay" if args.check else "build", summary["details_sha256"])


if __name__ == "__main__":
    main()
