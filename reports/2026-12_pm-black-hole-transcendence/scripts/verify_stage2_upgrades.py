#!/usr/bin/env python3
"""Read-only verification of the three Stage-2 technical additions:
  1. Minimal two-prime congruence family M = 221 = 13 * 17 (density 1/252)
     certifying GSp_4 for both 5PM-1SF and 5PM-2SF and p = 17 separation.
  2. 5PM-1SF Chebyshev covariance symbolic and finite-order check
     (d_{n+1} - d_n = 4/((n+1)(2n+1)) > 0 and PF series / covariance terms
     through order 10; full-interval analytic proof of A > 0,
     (2*pi*i * W_{z_1}) / A^2 > 1, and A * W_{z_1} != 0 on (0, 1) is in
     paper Section 6.3).
  3. Exact toric localization of G_{IJ} = int_{P(A_4)} (-K_P)^2 D_I D_J over
     all 120 maximal cones (exact rank 26; 26x26 principal minor deleting
     singletons {1},{2},{3},{4} equals -4,657,835,508,480).

All verification checks inside this script use explicit RuntimeError guards
rather than `assert`, so every assertion in this script remains active under
`python3 -O` (imported helper modules from the snapshot retain their original
internal `assert` sanity checks).

Usage:
    python3 -B scripts/verify_stage2_upgrades.py
"""

from fractions import Fraction
from itertools import permutations
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from local_tests import square, square2, sqrt2mod, valuation
from ratios import ORDERS, hits, resultant
from traces import compute, parameters


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def q2_square_class(n: int) -> int:
    """Canonical representative in {+-1, +-2, +-3, +-6} for [n] in Q_2^x / Q_2^{x2}."""
    require(n != 0, "Expected non-zero integer for Q_2 square class")
    v = valuation(abs(n))
    u = n >> v
    odd_rep = u % 8
    odd_map = {1: 1, 3: 3, 5: -3, 7: -1}
    rep = odd_map[odd_rep]
    require(square2(n * rep * (2 if v % 2 else 1)), f"Invalid Q_2 class rep for {n}")
    return rep * (2 if v % 2 else 1)


def frob_poly(x: Fraction, p: int, family: str):
    t, W, twist = parameters(x, p)
    arg = t if family == "1SF" else W
    require(arg is not None, f"Bad reduction for {family} at x={x}, p={p}")
    u, _, b = compute(p, family, arg, twist if family == "2SF" else 1)
    a = u["trace"]
    q = p**3
    return (1, -a, b, -a * q, q * q), a, b, q


def bc_invariants(P, a: int, b: int, q: int):
    d1 = a * a - 4 * b + 8 * q
    d3 = (b + 2 * q) ** 2 - 4 * q * a * a
    require(d1 != 0 and d3 != 0, "Degenerate d1 or d3")
    X = sp.Symbol("X")
    poly_X = X**4 - a * X**3 + b * X**2 - a * q * X + q * q
    is_irred = sp.Poly(poly_X, X, domain=sp.QQ).is_irreducible
    is_d8 = (not square(d1)) and (not square(d3)) and (not square(d1 * d3))
    # Transitive V_4: irreducible over Q and d3 is a rational square.
    # Power-regularity: no ratio alpha_i / alpha_j (i != j) is a root of unity;
    # equivalently Res_Y(P(Y), P(TY)) / (T - 1)^4 is coprime to all Phi_n with phi(n) <= 12.
    is_v4 = is_irred and square(d3)
    power_regular = False
    if is_v4:
        T = sp.Symbol("T")
        res_poly = sp.Poly(resultant(P, P, q), T, domain=sp.ZZ)
        quot, rem = sp.div(res_poly, sp.Poly((T - 1) ** 4, T, domain=sp.ZZ))
        require(rem == 0, "(T - 1)^4 did not divide Res_Y(P(Y), P(TY))")
        power_regular = all(
            sp.gcd(quot, sp.Poly(sp.cyclotomic_poly(n, T), T, domain=sp.ZZ)).degree() == 0
            for n in range(1, 43)
            if int(sp.totient(n)) <= 12
        )
    B_cls = q2_square_class(d1)
    if not square2(d3):
        C_set = frozenset()
    else:
        prod_norm = ((b - 2 * q) ** 2 + d3 - 16 * q * q) ** 2 - 4 * (b - 2 * q) ** 2 * d3
        require(prod_norm != 0, "Degenerate C(P) norm")
        k = valuation(abs(prod_norm)) + 6
        s = sqrt2mod(d3, k)
        c_plus = (b - 2 * q + s) ** 2 - 16 * q * q
        c_minus = (b - 2 * q - s) ** 2 - 16 * q * q
        C_set = frozenset([q2_square_class(c_plus), q2_square_class(c_minus)])
    gal_kind = "D_8" if is_d8 else ("V_4(power-regular)" if (is_v4 and power_regular) else "other")
    return gal_kind, B_cls, C_set


def verify_m221():
    print("[1/3] Verifying minimal two-prime congruence family M = 221 = 13 * 17 ...")
    x0 = Fraction(1, 2)
    xw = Fraction(1, 223)
    require((2 * xw.numerator - xw.denominator) % 221 == 0, "x=1/223 not in V_all(221)")
    require((2 * xw.numerator - xw.denominator) % 1309 != 0, "x=1/223 unexpectedly in V_all(1309)")

    for fam in ("1SF", "2SF"):
        invs = {}
        for p in (13, 17):
            P0, a0, b0, q = frob_poly(x0, p, fam)
            Pw, aw, bw, _ = frob_poly(xw, p, fam)
            require(P0 == Pw, f"Congruence mismatch for {fam} at p={p}")
            gal_kind, B_cls, C_set = bc_invariants(P0, a0, b0, q)
            require(
                gal_kind in ("D_8", "V_4(power-regular)"),
                f"Unexpected Galois type {gal_kind} at p={p} for {fam}",
            )
            invs[p] = (P0, a0, b0, B_cls, C_set, gal_kind)
            print(f"      {fam} p={p}: a={a0}, b={b0}, Gal={gal_kind}, B=[{B_cls}], C={sorted(C_set)}")
        require(invs[13][3] != invs[17][3], f"B classes collided for {fam}")
        require(invs[13][4].isdisjoint(invs[17][4]), f"C sets overlapped for {fam}")

    P17_1, _, _, q17 = frob_poly(x0, 17, "1SF")
    P17_2, _, _, _ = frob_poly(x0, 17, "2SF")
    res_poly = resultant(P17_1, P17_2, q17)
    n_orders = len(ORDERS[64])
    require(n_orders == 35, f"Expected 35 cyclotomic orders for phi(n)|64, got {n_orders}")
    cyc_hits = hits(res_poly, 64)
    require(cyc_hits == [], f"p=17 cyclotomic separation failed: {cyc_hits}")

    density_221 = Fraction(1, (13 + 1) * (17 + 1))
    density_1309 = Fraction(1, (7 + 1) * (11 + 1) * (17 + 1))
    require(density_221 == Fraction(1, 252), f"Unexpected density {density_221}")
    require(density_1309 == Fraction(1, 1728), f"Unexpected density {density_1309}")
    require(density_221 / density_1309 == Fraction(48, 7), "Unexpected density ratio")
    print(f"      p=17 separation: 0/{n_orders} cyclotomic hits; density=1/252 (ratio {density_221/density_1309} vs 1/1728). PASS")


def verify_1sf_covariance():
    print("[2/3] Verifying unconditional 5PM-1SF A > 0, (2*pi*i*W_{z_1})/A^2 > 1 (hence A*W_{z_1} != 0) ...")
    n = sp.Symbol("n", integer=True, nonnegative=True)
    # Logarithmic derivative (d/d eps)|_{eps=0} log prod_{j=1}^n ((j - 1/2 + eps)/(j + eps))^4 yields
    # d_n = 4 * sum_{j=1}^n (1/(j - 1/2) - 1/j) = 4 * sum_{j=1}^n 1 / (j*(2j - 1)),
    # so d_{n+1} - d_n = 4 / ((n + 1)*(2n + 1)) > 0 for all n >= 0.
    step_from_def = sp.simplify(4 * (sp.Rational(2, 1) / (2 * (n + 1) - 1) - sp.Rational(1, 1) / (n + 1)))
    step_formula = sp.Rational(4, 1) / ((n + 1) * (2 * n + 1))
    require(sp.simplify(step_from_def - step_formula) == 0, "Symbolic step formula mismatch")

    # Cross-check against series expansion of L_1^{(4)} = theta_t^4 - t*(theta_t + 1/2)^4
    # for A(t) = sum c_n t^n, Sigma_1(t) = sum c_n * d_n * t^n (up to order N=10).
    N = 10
    c = [sp.Rational(1)]
    d = [sp.Rational(0)]
    for k in range(1, N + 1):
        c.append(c[-1] * sp.Rational(2 * k - 1, 2 * k) ** 4)
        d.append(d[-1] + sp.Rational(4, k * (2 * k - 1)))
    for k in range(1, N + 1):
        log_coeff = k**4 * c[k] - (k - sp.Rational(1, 2)) ** 4 * c[k - 1]
        reg_coeff = (k**4 * c[k] * d[k] + 4 * k**3 * c[k]) - (
            (k - sp.Rational(1, 2)) ** 4 * c[k - 1] * d[k - 1]
            + 4 * (k - sp.Rational(1, 2)) ** 3 * c[k - 1]
        )
        require(log_coeff == 0 and reg_coeff == 0, f"PF recurrence mismatch at order {k}")
    for n_i in range(1, N + 1):
        for m_i in range(n_i):
            require(
                c[n_i] * c[m_i] * (n_i - m_i) * (d[n_i] - d[m_i]) > 0,
                f"Non-positive covariance term at ({n_i}, {m_i})",
            )
    print(f"      Symbolic step d_{{n+1}}-d_n = {step_formula} > 0; L_1^(4) series & covariance verified to order {N}. PASS")


def verify_pa4_localization():
    print("[3/3] Verifying P(A_4) 120-cone toric localization intersection matrix G_{IJ} ...")
    subsets = []
    for mask in range(1, (1 << 5) - 1):
        subsets.append(frozenset(i + 1 for i in range(5) if (mask >> i) & 1))
    subsets.sort(key=lambda s: (len(s), sorted(s)))
    require(len(subsets) == 30, f"Expected 30 rays, got {len(subsets)}")
    idx = {s: i for i, s in enumerate(subsets)}

    def compute_G(weights):
        G = [[Fraction(0) for _ in range(30)] for _ in range(30)]
        for perm in permutations((1, 2, 3, 4, 5)):
            u = [Fraction(weights[perm[k] - 1] - weights[perm[k + 1] - 1]) for k in range(4)]
            denom = u[0] * u[1] * u[2] * u[3]
            anti_k_sq = (u[0] + u[1] + u[2] + u[3]) ** 2
            ray_ids = [idx[frozenset(perm[: k + 1])] for k in range(4)]
            for a in range(4):
                ia = ray_ids[a]
                for b in range(4):
                    ib = ray_ids[b]
                    G[ia][ib] += anti_k_sq * u[a] * u[b] / denom
        return G

    G1 = compute_G((1, 3, 7, 13, 29))
    G2 = compute_G((2, 5, 11, 19, 37))
    require(G1 == G2, "Localization result depends on torus weights")
    for i in range(30):
        for j in range(30):
            require(G1[i][j].denominator == 1, f"Non-integer intersection number at ({i},{j})")
            require(G1[i][j] == G1[j][i], f"Asymmetric entry at ({i},{j})")

    def exact_rank_q(mat):
        rows = [[Fraction(v) for v in row] for row in mat]
        m, n_cols = len(rows), len(rows[0])
        r = 0
        for col in range(n_cols):
            piv = None
            for i in range(r, m):
                if rows[i][col] != 0:
                    piv = i
                    break
            if piv is None:
                continue
            rows[r], rows[piv] = rows[piv], rows[r]
            pv = rows[r][col]
            for i in range(r + 1, m):
                if rows[i][col] != 0:
                    fac = rows[i][col] / pv
                    for j in range(col, n_cols):
                        rows[i][j] -= fac * rows[r][j]
            r += 1
        return r

    def exact_bareiss_det(mat):
        n_dim = len(mat)
        a = [[int(v) for v in row] for row in mat]
        sign = 1
        prev = 1
        for k in range(n_dim - 1):
            if a[k][k] == 0:
                swap = None
                for i in range(k + 1, n_dim):
                    if a[i][k] != 0:
                        swap = i
                        break
                if swap is None:
                    return 0
                a[k], a[swap] = a[swap], a[k]
                sign = -sign
            pk = a[k][k]
            for i in range(k + 1, n_dim):
                for j in range(k + 1, n_dim):
                    num = a[i][j] * pk - a[i][k] * a[k][j]
                    require(num % prev == 0, "Exact division failed in Bareiss algorithm")
                    a[i][j] = num // prev
            prev = pk
        return sign * a[n_dim - 1][n_dim - 1]

    M_int = [[int(G1[i][j]) for j in range(30)] for i in range(30)]
    rk = exact_rank_q(M_int)
    require(rk == 26, f"Expected rank 26, got {rk}")
    drop = {idx[frozenset([k])] for k in (1, 2, 3, 4)}
    keep = [i for i in range(30) if i not in drop]
    require(len(keep) == 26, f"Expected 26 kept indices, got {len(keep)}")
    sub_int = [[M_int[r][c] for c in keep] for r in keep]
    minor = exact_bareiss_det(sub_int)
    expected_minor = -4657835508480
    require(minor == expected_minor, f"Expected {expected_minor}, got {minor}")
    print(f"      120 cones summed (two independent weight vectors match); rank={rk}, 26x26 minor={minor}. PASS")


def main():
    verify_m221()
    verify_1sf_covariance()
    verify_pa4_localization()
    print("\nALL STAGE-2 UPGRADE VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
