"""Exact symbolic and finite-field verification of five-loop arithmetic-group
certification and functional correspondence separation:
  1. Five-loop (n=6) alternating Euler characteristic chi_c^{sgn}(X_{5,t}) = 5,
     inverse Fourier-Mobius trace formula:
       a_q = N_6 - 5 q N_4 + 6 q^2 N_2 - q^4 + 11 q^3 - 41 q^2 + 61 q - 29.
  2. Independent finite-field counts over F_7, F_49, F_343 at t == 6 (mod 7)
     via (a) 1D scaling DP, (b) full 2D pair/triple convolution with no scaling
     reduction, and (c) direct brute-force Mobius sum over all monic sextics
     over F_7: a_7 = 41, a_49 = -3499, a_343 = 131081, uniquely fixing eps = +1
     and f_7(X) = (X - 49)(X^4 + 8 X^3 + 2982 X^2 + 19208 X + 5764801).
  3. 2-adic irreducibility of the quartic factor (disc_Y = 7344 = 2^4 * 459,
     459 == 3 mod 8; Nm(Y^2 - 4*7^4) = 59976000 = 2^6 * 937125, 937125 == 5 mod 8)
     and 7-adic Newton slopes (0, 1, 2, 3, 4).
  4. Exact global quadratic determinant character eps_t = chi_{t(t-4)(t-16)(t-36)}
     (Prop 5.7(iii)), verified via Wronskian Q_5, Z[1/30]-section f(6) = 3600,
     and all 12 trace entries (a_p, a_{p^2}, a_{p^3}) across p in {7, 11, 13, 17}
     by both exact 1D scaling DP (multi-prime int64 CRT) and Kloosterman inversion.
  5. Explicit five-loop recursive sequence p_1 = 11, p_{j+1} = min{p prime: p > 41 p_j + 7},
     t_j = 41 + 7/p_j (j = 1..6, starting at t_1 = 458/11).
  6. Exact local monodromy Jordan types of H_4 at s = 0 ([2, 2], giving [3, 1, 1]
     on wedge^2_0 W_4(1)) vs. H_5 at t = 0 (-1:[1], +1:[2, 2]) and t in {4, 16, 36}
     (-1:[1], +1:[1, 1, 1, 1]), confirming the [3, 1, 1] correspondence obstruction.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import factorial
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import numpy as np
import sympy as sp
from sympy.functions.combinatorial.numbers import stirling
from sympy.polys.domains import GF

from picard_fuchs import t
from jet_determinants import build_H_L


def cycles(perm):
    seen = set()
    cnt = 0
    for i in perm:
        if i not in seen:
            cnt += 1
            while i not in seen:
                seen.add(i)
                i = perm[i]
    return cnt


def verify_five_loop_euler_and_fourier():
    n = 6
    chi = {1: 0, 2: 2}
    for m in range(3, n + 1):
        chi[m] = -2 * (-1) ** (m - 3) - 2 * chi[m - 1]
    freq = Counter(map(cycles, permutations(range(n))))
    e = sum(v * (-1) ** (n - k) * chi[k] for k, v in freq.items())
    assert e == 5 * factorial(n)
    print(f"S_6: chi by cycle count {chi}, sign Euler = {e // factorial(n)}  [PASS]")

    q, K, h = sp.symbols("q K h")
    poly = sp.series(1 / (1 + K * h + q * h * h), h, 0, 7).removeO().coeff(h, 6)
    assert sp.expand(poly - (K ** 6 - 5 * q * K ** 4 + 6 * q ** 2 * K ** 2 - q ** 3)) == 0
    corr = sp.expand((1 - q - poly.subs(K, q - 1)) - 2 * (1 - poly.subs(K, -1)))
    expected = -q ** 4 + 11 * q ** 3 - 41 * q ** 2 + 61 * q - 29
    assert sp.expand(corr - q ** 2 * expected) == 0
    print(f"5-loop Fourier polynomial P_6(K) = {poly}, correction = {expected}  [PASS]")


def make_field(p: int, deg: int):
    x = sp.Symbol("x")
    K = GF(p)
    if deg == 1:
        q = p
        add = ((np.arange(q)[:, None] + np.arange(q)[None, :]) % p).astype(np.int32)
        sub = ((np.arange(q)[:, None] - np.arange(q)[None, :]) % p).astype(np.int32)
        mul = ((np.arange(q)[:, None] * np.arange(q)[None, :]) % p).astype(np.int32)
        inv = np.zeros(q, dtype=np.int32)
        for a in range(1, q):
            inv[a] = pow(a, p - 2, p)
        return q, add, sub, mul, inv
    irred = None
    for coeffs in np.ndindex(*([p] * deg)):
        f = sp.Poly([1] + list(coeffs), x, domain=K)
        if f.is_irreducible:
            irred = f
            break
    assert irred is not None
    q = p ** deg
    elems = []
    for idx in range(q):
        c, v = [], idx
        for _ in range(deg):
            c.append(v % p)
            v //= p
        elems.append(c)

    def encode(c):
        res = 0
        for i in range(deg - 1, -1, -1):
            res = res * p + (c[i] % p)
        return res

    irred_c = [int(c) % p for c in irred.all_coeffs()][::-1]
    add = np.zeros((q, q), dtype=np.int32)
    sub = np.zeros((q, q), dtype=np.int32)
    mul = np.zeros((q, q), dtype=np.int32)
    for i in range(q):
        ci = elems[i]
        for j in range(q):
            cj = elems[j]
            add[i, j] = encode([(ci[k] + cj[k]) % p for k in range(deg)])
            sub[i, j] = encode([(ci[k] - cj[k]) % p for k in range(deg)])
            prod = [0] * (2 * deg - 1)
            for a in range(deg):
                for b in range(deg):
                    prod[a + b] = (prod[a + b] + ci[a] * cj[b]) % p
            for k in range(2 * deg - 2, deg - 1, -1):
                lead = prod[k]
                if lead:
                    for j2 in range(deg):
                        prod[k - deg + j2] = (prod[k - deg + j2] - lead * irred_c[j2]) % p
                    prod[k] = 0
            mul[i, j] = encode(prod[:deg])
    inv = np.zeros(q, dtype=np.int32)
    for a in range(1, q):
        res, base, e = 1, a, q - 2
        while e:
            if e & 1:
                res = mul[res, base]
            base = mul[base, base]
            e >>= 1
        inv[a] = res
        assert mul[a, res] == 1
    return q, add, sub, mul, inv


def count_5loop_dp(p: int, deg: int, t_mod: int):
    """1D scaling-reduced DP for N_2, N_4, N_6 over F_{p^deg}."""
    q, _, sub, mul, inv = make_field(p, deg)
    c1 = np.zeros(q, dtype=np.int64)
    c00 = 1
    units = np.arange(1, q, dtype=np.int32)
    inv_u = inv[units]
    s_vec = sub[1, units]
    r_mat = sub[:, inv_u]
    prod_mat = mul[s_vec[None, :], r_mat]
    N = {}
    for m in range(1, 7):
        new_c00 = (q - 1) * int(c1[1])
        vals = c1[prod_mat]
        vals[:, 0] = c1[0]
        vals[1, 0] = c00
        c1, c00 = vals.sum(axis=1), new_c00
        N[m] = int(c1[t_mod % p])
    aq = N[6] - 5 * q * N[4] + 6 * (q ** 2) * N[2] - q ** 4 + 11 * (q ** 3) - 41 * (q ** 2) + 61 * q - 29
    return N[2], N[4], N[6], aq


def count_5loop_2d_indep(p: int, deg: int, t_mod: int):
    """Independent 2D pair/triple convolution without scaling reduction."""
    q, add, sub, _, inv = make_field(p, deg)
    units = np.arange(1, q, dtype=np.int32)
    inv_u = inv[units]
    pair = np.zeros((q, q), dtype=np.int64)
    s_mat = add[units[:, None], units[None, :]]
    r_mat = add[inv_u[:, None], inv_u[None, :]]
    np.add.at(pair, (s_mat.ravel(), r_mat.ravel()), 1)
    assert pair.sum() == (q - 1) ** 2
    N2 = int(pair[1, t_mod % p])
    N4 = int((pair * pair[sub[1, :][:, None], sub[t_mod % p, :][None, :]]).sum())
    triple = np.zeros((q, q), dtype=np.int64)
    for x in units:
        ix = inv[x]
        triple += pair[sub[:, x][:, None], sub[:, ix][None, :]]
    assert triple.sum() == (q - 1) ** 3
    N6 = int((triple * triple[sub[1, :][:, None], sub[t_mod % p, :][None, :]]).sum())
    aq = N6 - 5 * q * N4 + 6 * (q ** 2) * N2 - q ** 4 + 11 * (q ** 3) - 41 * (q ** 2) + 61 * q - 29
    return N2, N4, N6, aq


def brute_force_sextic_mobius(p: int, t_mod: int) -> int:
    """Direct Mobius sum over all monic sextics X^6 - X^5 + c4 X^4 + c3 X^3 + c2 X^2 - t*c*X + c (c!=0)."""
    X = sp.Symbol("X")
    K = GF(p)
    total = 0
    for c in range(1, p):
        c1 = (-t_mod * c) % p
        for c4 in range(p):
            for c3 in range(p):
                for c2 in range(p):
                    f = sp.Poly([1, p - 1, c4, c3, c2, c1, c], X, domain=K)
                    facs = f.factor_list()[1]
                    if all(mult == 1 for _, mult in facs):
                        total += (-1) ** len(facs)
    return total


def valuation(a: int, p: int) -> int:
    assert a != 0
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    return v


def newton_slopes(poly_desc: list[int], p: int) -> list[Fraction]:
    hull = []
    slopes = []
    for i, a in enumerate(reversed(poly_desc)):
        if a == 0:
            continue
        v = valuation(a, p)
        while hull:
            j, w = hull[-1]
            s = Fraction(v - w, i - j)
            if not slopes or slopes[-1] < s:
                slopes.append(s)
                break
            slopes.pop()
            hull.pop()
        hull.append((i, v))
    return sorted(-s for k, s in enumerate(slopes) for _ in range(hull[k + 1][0] - hull[k][0]))


def verify_five_loop_p7_certificate():
    p, t_mod = 7, 6
    traces = {}
    for deg in (1, 2, 3):
        dp_res = count_5loop_dp(p, deg, t_mod)
        indep_res = count_5loop_2d_indep(p, deg, t_mod)
        assert dp_res == indep_res
        N2, N4, N6, aq = dp_res
        traces[deg] = aq
        print(f"p=7, q={p**deg:3d}, t==6 mod 7: N2={N2}, N4={N4}, N6={N6}, a_q={aq}  [DP == 2D-indep PASS]")
    bf_a7 = brute_force_sextic_mobius(p, t_mod)
    assert bf_a7 == traces[1] == 41
    assert traces[2] == -3499
    assert traces[3] == 131081
    print(f"Brute-force sextic Mobius sum over F_7: a_7 = {bf_a7}  [PASS]")

    a1, a2, a3 = traces[1], traces[2], traces[3]
    e1 = a1
    e2 = (a1 ** 2 - a2) // 2
    e3 = (a1 ** 3 - 3 * a1 * a2 + 2 * a3) // 6
    assert 2 * e2 == a1 ** 2 - a2
    assert 6 * e3 == a1 ** 3 - 3 * a1 * a2 + 2 * a3
    assert e2 == 2590 and e3 == 126910
    assert e3 == (p ** 2) * e2  # uniquely fixes orthogonal sign eps = +1
    e4 = (p ** 6) * e1
    e5 = p ** 10

    X = sp.Symbol("X")
    f7 = X ** 5 - e1 * X ** 4 + e2 * X ** 3 - e3 * X ** 2 + e4 * X - e5
    g7 = X ** 4 + 8 * X ** 3 + 2982 * X ** 2 + 19208 * X + 5764801
    assert sp.expand(f7 - (X - 49) * g7) == 0
    print(f"f_7(X) = (X - 49)*({g7})  [PASS]")

    # 2-adic irreducibility of g7: a = -8, b = 2982, r = 7^4 = 2401
    a_g, b_g, r_g = -8, 2982, 7 ** 4
    disc_Y = a_g ** 2 - 4 * (b_g - 2 * r_g)
    nm = (b_g + 2 * r_g) ** 2 - 4 * r_g * (a_g ** 2)
    assert disc_Y == 7344 and valuation(disc_Y, 2) == 4 and (disc_Y // 16) % 8 == 3
    assert nm == 59976000 and valuation(nm, 2) == 6 and (nm // 64) % 8 == 5
    print(
        f"2-adic irreducibility: disc_Y = {disc_Y} = 2^4*459 (459==3 mod 8), "
        f"Nm(Y^2-4*7^4) = {nm} = 2^6*937125 (937125==5 mod 8)  [PASS]"
    )

    # 7-adic Newton slopes of g7 and f7
    slopes_g = newton_slopes([1, 8, 2982, 19208, 5764801], 7)
    slopes_f = newton_slopes([1, -e1, e2, -e3, e4, -e5], 7)
    assert slopes_g == [Fraction(0), Fraction(1), Fraction(3), Fraction(4)]
    assert slopes_f == [Fraction(0), Fraction(1), Fraction(2), Fraction(3), Fraction(4)]
    print(f"7-adic root valuations of f_7: {[int(s) for s in slopes_f]}  [PASS]")


def verify_five_loop_sequence(count: int = 6):
    primes = [11]
    while len(primes) < count:
        primes.append(int(sp.nextprime(41 * primes[-1] + 7)))
    expected = [11, 461, 18911, 775361, 31789819, 1303382603]
    assert primes[: len(expected)] == expected
    ts = [sp.Rational(41 * p + 7, p) for p in primes]
    for j, (pj, tj) in enumerate(zip(primes, ts), start=1):
        assert pj > 6 and sp.igcd(pj, 7) == 1 and tj > 36
        assert (tj.p - 41 * tj.q) % 7 == 0 and tj.q % 7 != 0
        assert tj.q == pj and tj.p % pj != 0
        for pi, ti in zip(primes[: j - 1], ts[: j - 1]):
            assert pi % pj != 0
            ti_mod = (ti.p * pow(ti.q, -1, pj)) % pj
            assert ti_mod not in (0, 4, 16, 36)
    print(f"Explicit 5-loop sequence (j=1..{count}): p = {primes}, t_1 = {ts[0]}  [PASS]")


def local_jordan_blocks(L: int, t0: int) -> dict[sp.Expr, list[int]]:
    """Compute exact local monodromy Jordan blocks of H_L at finite singularity t = t0."""
    h_vec = build_H_L(L)
    p_vec = [sp.Integer(0)] * (L + 1)
    for k in range(L + 1):
        for j in range(k + 1):
            p_vec[j] = sp.expand(p_vec[j] + h_vec[k] * stirling(k, j, kind=2) * t ** j)
    u = sp.Symbol("u")
    q_vec = [sp.expand(p.subs(t, t0 + u)) for p in p_vec]
    vals = []
    for j in range(L + 1):
        poly = sp.Poly(q_vec[j], u)
        vals.append(999 if poly.is_zero else min(d[0] for d in poly.monoms()) - j)
    m0 = min(vals)
    assert vals[L] == m0
    P_polys = [sp.Poly(sp.cancel(q_vec[j] / u ** (m0 + j)), u) for j in range(L + 1)]
    max_r = max(P.degree() for P in P_polys if not P.is_zero)
    rho = sp.Symbol("rho")
    A = []
    for r in range(max_r + 1):
        poly_r = sp.Integer(0)
        for j in range(L + 1):
            c = P_polys[j].nth(r)
            if c != 0:
                ff = sp.Integer(1)
                for a in range(j):
                    ff *= (rho - a)
                poly_r += c * ff
        A.append(sp.expand(poly_r))
    roots = sp.roots(A[0], rho)
    cosets: dict[sp.Expr, list[tuple[sp.Expr, int]]] = {}
    for rt, mult in roots.items():
        frac = rt - sp.floor(rt)
        cosets.setdefault(frac, []).append((rt, mult))
    out: dict[sp.Expr, list[int]] = {}
    for frac, rlist in cosets.items():
        rlist.sort()
        r_min, r_max = rlist[0][0], rlist[-1][0]
        span = int(r_max - r_min)
        total_mult = sum(m for _, m in rlist)
        dims = []
        for M in range(total_mult):
            nvars = (M + 1) * (span + 1)
            Mat = sp.zeros(nvars, nvars)

            def idx(m_i, k_i):
                return m_i * (span + 1) + k_i

            for k_i in range(span + 1):
                for r_i in range(min(k_i + 1, len(A))):
                    alpha = r_min + k_i - r_i
                    cur = A[r_i]
                    fact = 1
                    derivs = []
                    for d_i in range(M + 1):
                        derivs.append(cur.subs(rho, alpha) / fact)
                        cur = sp.diff(cur, rho)
                        fact *= d_i + 1
                    for s_i in range(M + 1):
                        for d_i in range(s_i + 1):
                            Mat[idx(s_i - d_i, k_i), idx(s_i, k_i - r_i)] += derivs[d_i]
            null_dim = len(Mat.nullspace())
            dims.append(null_dim)
            if null_dim == total_mult:
                break
        d_seq = [0] + dims
        ge_j = [d_seq[j] - d_seq[j - 1] for j in range(1, len(d_seq))]
        blocks = []
        for sz in range(len(ge_j), 0, -1):
            cnt = ge_j[sz - 1] - (ge_j[sz] if sz < len(ge_j) else 0)
            blocks.extend([sz] * cnt)
        out[sp.exp(2 * sp.pi * sp.I * frac)] = blocks
    return out


def verify_five_vs_four_local_monodromy():
    # Direct A_0, A_1 check at t = 0 for H_4 and H_5
    rho = sp.Symbol("rho")
    h4 = build_H_L(4)
    A0_4 = sp.expand(sum(sp.Poly(h4[j], t).nth(0) * rho ** j for j in range(5)))
    A1_4 = sp.expand(sum(sp.Poly(h4[j], t).nth(1) * rho ** j for j in range(5)))
    assert sp.expand(A0_4 - (-225 * rho ** 2 * (rho - 1) ** 2)) == 0
    assert sp.expand(A1_4 - (259 * rho ** 4 + 26 * rho ** 2)) == 0
    assert A1_4.subs(rho, 0) == 0 and sp.diff(A1_4, rho).subs(rho, 0) == 0

    h5 = build_H_L(5)
    A0_5 = sp.expand(sum(sp.Poly(h5[j], t).nth(0) * rho ** j for j in range(6)))
    A1_5 = sp.expand(sum(sp.Poly(h5[j], t).nth(1) * rho ** j for j in range(6)))
    assert sp.expand(A0_5 - (-1152 * rho ** 2 * (rho - 1) ** 2 * (2 * rho - 1))) == 0
    assert sp.expand(A1_5 - (4 * rho ** 3 * (196 * rho ** 2 + 59))) == 0
    assert A1_5.subs(rho, 0) == 0 and sp.diff(A1_5, rho).subs(rho, 0) == 0

    j4_0 = local_jordan_blocks(4, 0)
    assert j4_0 == {sp.Integer(1): [2, 2]}
    for s0 in (1, 9, 25):
        assert local_jordan_blocks(4, s0) == {sp.Integer(1): [2, 1, 1]}

    j5_0 = local_jordan_blocks(5, 0)
    assert j5_0 == {sp.Integer(1): [2, 2], sp.Integer(-1): [1]}
    for t0 in (4, 16, 36):
        assert local_jordan_blocks(5, t0) == {sp.Integer(1): [1, 1, 1, 1], sp.Integer(-1): [1]}

    print("Local monodromy Jordan types verified:")
    print(f"  W_4 at s=0: {j4_0}  =>  wedge^2_0 W_4(1) at s=0 has unipotent type [3, 1, 1]")
    print(f"  W_5 at t=0: {j5_0}; at t in {{4,16,36}}: {{1: [1,1,1,1], -1: [1]}} (order-2 reflections)")
    print("  [3, 1, 1] never occurs on W_5 => algebraic correspondence obstruction  [PASS]")


def build_ff_tables_5loop(p: int, deg: int):
    """Build exact finite-field tables for F_{p^deg} (vectorized, no O(q^2) Python loops)."""
    q = p ** deg
    if deg == 1:
        sub = (np.arange(q)[:, None] - np.arange(q)[None, :]) % p
        mul = (np.arange(q)[:, None] * np.arange(q)[None, :]) % p
        inv = np.array([0] + [pow(int(x), p - 2, p) for x in range(1, q)], dtype=np.int32)
        g = sp.primitive_root(p)
        exp_tbl = np.array([pow(g, e, p) for e in range(q - 1)], dtype=np.int32)
        log_tbl = np.full(q, -1, dtype=np.int32)
        for e, val in enumerate(exp_tbl):
            log_tbl[val] = e
        tr_exp = exp_tbl.copy()
        units = np.arange(1, q, dtype=np.int32)
        s_vec = sub[1, units]
        r_mat = sub[:, inv[units]]
        prod_mat = mul[s_vec[None, :], r_mat]
        return q, prod_mat, exp_tbl, log_tbl, tr_exp

    x = sp.Symbol("x")
    Kdom = GF(p)
    poly = None
    for coeffs in np.ndindex(*([p] * deg)):
        f = sp.Poly([1] + list(coeffs), x, domain=Kdom)
        if f.is_irreducible:
            poly = [int(c) % p for c in f.all_coeffs()]
            break
    assert poly is not None
    vecs = np.zeros((q, deg), dtype=np.int32)
    for idx in range(q):
        v = idx
        for j in range(deg):
            vecs[idx, j] = v % p
            v //= p
    powers = p ** np.arange(deg, dtype=np.int32)
    sub = ((vecs[:, None, :] - vecs[None, :, :]) % p) @ powers
    red = (-np.array(poly[1:][::-1], dtype=np.int32)) % p
    Mmat = np.zeros((deg, deg), dtype=np.int32)
    for j in range(deg):
        if j + 1 < deg:
            Mmat[j + 1, j] = 1
        else:
            Mmat[:, j] = red
    tr_basis = np.zeros(deg, dtype=np.int32)
    Mk = np.eye(deg, dtype=np.int32)
    for k in range(deg):
        tr_basis[k] = int(np.trace(Mk)) % p
        Mk = (Mk @ Mmat) % p
    tr = (vecs @ tr_basis) % p

    def mul_vec(a, b):
        res = np.zeros(2 * deg - 1, dtype=np.int64)
        for i in range(deg):
            if a[i]:
                res[i : i + deg] += a[i] * b
        for i in range(2 * deg - 2, deg - 1, -1):
            c = res[i] % p
            if c:
                res[i - deg : i] = (res[i - deg : i] + c * red) % p
        return (res[:deg] % p).astype(np.int32)

    def pow_vec(a, e):
        res = np.zeros(deg, dtype=np.int32)
        res[0] = 1
        base = a.copy()
        while e:
            if e & 1:
                res = mul_vec(res, base)
            base = mul_vec(base, base)
            e >>= 1
        return res

    facs = list(sp.factorint(q - 1).keys())
    gen = None
    for idx in range(2, q):
        v = vecs[idx]
        if all(not (pow_vec(v, (q - 1) // f)[0] == 1 and pow_vec(v, (q - 1) // f)[1:].sum() == 0) for f in facs):
            gen = v
            break
    assert gen is not None
    exp_tbl = np.zeros(q - 1, dtype=np.int32)
    log_tbl = np.full(q, -1, dtype=np.int32)
    cur = np.zeros(deg, dtype=np.int32)
    cur[0] = 1
    for e in range(q - 1):
        idx = int(cur @ powers)
        exp_tbl[e] = idx
        log_tbl[idx] = e
        cur = mul_vec(cur, gen)
    inv = np.zeros(q, dtype=np.int32)
    for idx in range(1, q):
        inv[idx] = exp_tbl[(-log_tbl[idx]) % (q - 1)]
    units = np.arange(1, q, dtype=np.int32)
    s_vec = sub[1, units]
    r_mat = sub[:, inv[units]]
    ls = log_tbl[s_vec][None, :]
    lr = log_tbl[r_mat]
    prod_mat = np.where((ls >= 0) & (lr >= 0), exp_tbl[(ls + lr) % (q - 1)], 0)
    tr_exp = tr[exp_tbl]
    return q, prod_mat, exp_tbl, log_tbl, tr_exp


def count_5loop_dp_crt(p: int, deg: int, t_mod: int, tables=None):
    """Exact 1D scaling-reduced DP for N_2, N_4, N_6 and a_q over F_{p^deg} via multi-prime int64 CRT.
    Note: shares finite-field tables from build_ff_tables_5loop with count_5loop_kloosterman.
    """
    from sympy.ntheory.modular import crt
    if tables is None:
        tables = build_ff_tables_5loop(p, deg)
    q, prod_mat, _, _, _ = tables
    mods = [100000007, 100000037, 100000039, 100000049]
    assert (q - 1) * max(mods) < (1 << 62), "int64 row-sum overflow guard"
    assert sp.prod(mods) > (q - 1) ** 5, "CRT dynamic range guard for N_6"
    res_N = {2: [], 4: [], 6: []}
    t_idx = t_mod % p
    for M in mods:
        c1 = np.zeros(q, dtype=np.int64)
        c00 = 1
        for m in range(1, 7):
            new_c00 = ((q - 1) * int(c1[1])) % M
            new_c1 = np.empty(q, dtype=np.int64)
            c1_0 = int(c1[0])
            step = 256
            for start in range(0, q, step):
                end = min(q, start + step)
                vals = c1[prod_mat[start:end]]
                vals[:, 0] = c1_0
                if start <= 1 < end:
                    vals[1 - start, 0] = c00
                new_c1[start:end] = vals.sum(axis=1) % M
            c1, c00 = new_c1, new_c00
            if m in res_N:
                res_N[m].append(int(c1[t_idx]))
    N = {m: int(crt(mods, res_N[m])[0]) for m in (2, 4, 6)}
    corr6 = -q ** 4 + 11 * (q ** 3) - 41 * (q ** 2) + 61 * q - 29
    aq = N[6] - 5 * q * N[4] + 6 * (q ** 2) * N[2] + corr6
    return N[2], N[4], N[6], aq


def count_5loop_kloosterman(p: int, deg: int, t_mod: int, tables=None) -> int:
    """Exact additive-character / Kloosterman inversion for 5-loop a_q over F_{p^deg} via int64 CRT."""
    from sympy.ntheory.modular import crt
    if tables is None:
        tables = build_ff_tables_5loop(p, deg)
    q, _, _, log_tbl, tr_exp = tables
    primes_M = []
    cand = 10 ** 7 + 1
    while len(primes_M) < 4:
        if (cand - 1) % p == 0 and sp.isprime(cand):
            primes_M.append(cand)
        cand += 2
    L = q - 1
    assert L * (max(primes_M) ** 2) < (1 << 62), "int64 dot-product overflow guard"
    assert sp.prod(primes_M) > 2 * (q ** 3), "CRT dynamic range guard for 5-loop trace"
    idx_t = int(log_tbl[t_mod % p])
    residues = []
    for M in primes_M:
        z = None
        for base in range(2, M):
            cz = pow(base, (M - 1) // p, M)
            if cz != 1:
                z = cz
                break
        z_pows = np.array([pow(z, r, M) for r in range(p)], dtype=np.int64)
        f = z_pows[tr_exp]
        f_rev2 = np.concatenate([f, f])[::-1]
        K_exp = np.empty(L, dtype=np.int64)
        for b in range(L):
            K_exp[b] = int(np.dot(f, f_rev2[L - 1 - b : 2 * L - 1 - b])) % M
        qm = q % M
        K2 = (K_exp * K_exp) % M
        K4 = (K2 * K2) % M
        K6 = (K4 * K2) % M
        P6v = (K6 - 5 * qm * K4 + 6 * ((qm * qm) % M) * K2 - pow(qm, 3, M)) % M
        Kt = np.roll(K_exp, -idx_t)
        S_val = (int(np.sum((Kt * P6v) % M)) + (1 - qm) - 2) % M
        aq_m = (S_val * pow((qm * qm) % M, M - 2, M)) % M
        residues.append(aq_m)
    val, mod_all = crt(primes_M, residues)
    if val > mod_all // 2:
        val -= mod_all
    return int(val)


def verify_five_loop_quadratic_character():
    """Verify exact 5-loop quadratic character eps_t = chi_{t(t-4)(t-16)(t-36)} (Prop 5.7(iii)),
    including the t=458/11, p=13 negative-sign regression check (lambda(Frob_13) = -13^3 = -2197),
    the 5-loop Abel-Wronskian identity Q(t) = (5/2)(t P'(t) - P(t)), the Z[1/30]-section s=6,
    and full elimination of all 15 nontrivial d | +-30 via p in {7, 11, 13, 17} with full
    dual-algorithm cross-checks (1D scaling DP via CRT == Kloosterman inversion) on every
    (p, deg) entry (all 12 traces, deg = 1, 2, 3).
    """
    h5 = build_H_L(5)
    P5 = sp.expand((t - 4) * (t - 16) * (t - 36))
    assert sp.expand(h5[5] - P5) == 0
    assert sp.expand(h5[4] - sp.Rational(5, 2) * (t * sp.diff(P5, t) - P5)) == 0
    f_poly = t * P5
    assert int(f_poly.subs(t, 6)) == 3600 == (2 ** 4) * (3 ** 2) * (5 ** 2)
    print("5-loop Abel-Wronskian Q_5 = (5/2)(t P_5' - P_5) and Z[1/30]-section f(6) = 3600  [PASS]")

    samples = [
        ("t=458/11", sp.Rational(458, 11), 7, 6, (41, -3499, 131081), 2590, 1),
        ("t=41", sp.Rational(41, 1), 11, 8, (-157, 12725, -3225997), 5962, -1),
        ("t=458/11", sp.Rational(458, 11), 13, 5, (-57, 74021, 11704503), -35386, -1),
        ("t=458/11", sp.Rational(458, 11), 17, 3, (323, 6341, -56254717), 48994, -1),
    ]
    for label, t_rat, p, t_mod_exp, expected_a, expected_e2, expected_eps in samples:
        t_mod = (int(t_rat.p) * pow(int(t_rat.q), -1, p)) % p
        assert t_mod == t_mod_exp
        assert t_mod not in {0, 4 % p, 16 % p, 36 % p}
        a_kl_list = []
        for deg in (1, 2, 3):
            tables = build_ff_tables_5loop(p, deg)
            a_kl = count_5loop_kloosterman(p, deg, t_mod, tables=tables)
            _, _, _, a_dp = count_5loop_dp_crt(p, deg, t_mod, tables=tables)
            assert a_dp == a_kl == expected_a[deg - 1]
            a_kl_list.append(a_kl)
        a_kl = tuple(a_kl_list)
        a1, a2, a3 = a_kl
        e2 = (a1 ** 2 - a2) // 2
        e3 = (a1 ** 3 - 3 * a1 * a2 + 2 * a3) // 6
        assert e2 == expected_e2 and e2 != 0
        assert e3 == expected_eps * (p ** 2) * e2
        disc_val = (t_mod * (t_mod - 4) * (t_mod - 16) * (t_mod - 36)) % p
        leg = int(sp.legendre_symbol(disc_val, p))
        assert expected_eps == leg
        lam = expected_eps * (p ** 3)
        print(
            f"  {label:8s}, p={p:2d} (tbar={t_mod}): a={a_kl}, e2={e2}, "
            f"eps={expected_eps:+d} == leg, lambda(Frob_{p})={lam}  [DP == Kloosterman PASS]"
        )

    # Confirm the 4 primes {7, 11, 13, 17} eliminate all 15 nontrivial squarefree d | +-30
    survivors = []
    for sgn in (1, -1):
        for d in (1, 2, 3, 5, 6, 10, 15, 30):
            val = sgn * d
            if all(int(sp.legendre_symbol(val, p)) == 1 for p in (7, 11, 13, 17)):
                survivors.append(val)
    assert survivors == [1]
    print("4-prime Legendre elimination over d | +-30: unique survivor d = +1 => eps_t = chi_{t(t-4)(t-16)(t-36)}  [PASS]")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization to preserve assertions.")
    verify_five_loop_euler_and_fourier()
    verify_five_loop_p7_certificate()
    verify_five_loop_quadratic_character()
    verify_five_loop_sequence(6)
    verify_five_vs_four_local_monodromy()
    print("\nALL FIVE-LOOP CERTIFICATE, QUADRATIC CHARACTER & LOCAL MONODROMY CHECKS PASSED!")
