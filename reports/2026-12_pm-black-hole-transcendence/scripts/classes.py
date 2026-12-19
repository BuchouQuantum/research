"""Enumerate certificates for the connected GSp4 criterion over Q_2."""
from itertools import combinations
from math import isqrt, prod

from local_tests import valuation, square, square2
from ratios import separation


def square_class(n):
    """Representative of nonzero Q2*/Q2*2 as odd part mod 8 times 1 or 2."""
    v = valuation(n)
    return ((n >> v) % 8) << (v % 2)


def quadratic_subfields(k):
    """Quadratic subfields of the local quartic field for the witnesses.
    A non-Galois quartic or cyclic quartic has a unique quadratic subfield.
    For a biquadratic field we use the case N square already over Q.
    """
    assert k["Q2_irreducible"]
    D, N, C = k["D"], k["N"], k["C"]
    if not square2(N):
        return [square_class(D)]
    if not square(N) or not k["a"]:
        return None  # not needed by the chosen witnesses
    # (sqrt(delta1) +/- sqrt(delta2))^2 = C +/- 2 sqrt(N).
    vals = {square_class(x) for x in (D, C-2*isqrt(N), C+2*isqrt(N))}
    assert len(vals) == 3 and 1 not in vals
    return sorted(vals)


def witness(family_rows, mode):
    """The commutant embeds into both power-centralizers. A field of
    degree four with no common subfield with one other factor suffices.
    """
    for p, k in family_rows.items():
        if not (k["power_regular"] and k["Q2_irreducible"]):
            continue
        for q, j in family_rows.items():
            if p == q or not j["power_regular"]:
                continue
            if mode == "D8_and_root" and "D8" not in (k["Galois"], j["Galois"]):
                continue
            out = dict(quartic_prime=p, auxiliary_prime=q, P=k["P"], auxiliary_P=j["P"])
            if j["strong_Hensel"]:
                return dict(out, proof="linear", Hensel=j["strong_Hensel"])
            if mode == "disjoint" and not j["D_sq2"] and not j["Q2_irreducible"]:
                # Each of its two quadratic factors generates Q2(sqrt(D_j)).
                sub = quadratic_subfields(k)
                aux = square_class(j["D"])
                if sub and aux not in sub:
                    return dict(out, proof="disjoint quadratic fields",
                                quartic_subfields=sub, auxiliary_field=aux)
    return None


def congruences(base):
    """Search all subsets at most as large as the supplied initial bound.
    The search always uses a pair of distinct primes per family.
    """
    primes = sorted(set(base["1SF"]) | set(base["2SF"]))
    sep = {p: separation(base["1SF"][p], base["2SF"][p])["all_35_gcd_one"]
           for p in primes if all(p in base[s] for s in base)}
    candidates = sorted((prod(c), c) for r in range(2, 5)
                        for c in combinations(primes, r) if prod(c) <= 5083)
    ans = {}
    for mode in ("disjoint", "linear", "D8_and_root"):
        best = {}
        for m, primes_used in candidates:
            both = {}
            for s, data in base.items():
                selection = {p: data[p] for p in primes_used if p in data}
                cert = witness(selection, mode)
                if cert:
                    both[s] = cert
                    best.setdefault(s, dict(M=m, residue=pow(2, -1, m), primes=primes_used,
                                            witnesses={s: cert}))
            separating = [p for p in primes_used if sep.get(p)]
            if len(both) == 2 and separating:
                best["joint"] = dict(M=m, residue=pow(2, -1, m), primes=primes_used,
                                     witnesses=both, separating_primes=separating)
                break
        assert len(best) == 3
        ans[mode] = best
    assert [ans["disjoint"][s]["M"] for s in ("1SF", "2SF", "joint")] == [119, 187, 187]
    assert [ans["linear"][s]["M"] for s in ("1SF", "2SF", "joint")] == [187, 391, 4301]
    assert ans["D8_and_root"]["joint"]["M"] == 5083
    return ans
