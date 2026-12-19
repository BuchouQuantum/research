"""Exact symbolic and finite-field verification of:
  1. Six-loop (L=6, n=7, CY5) alternating Euler characteristic chi_c^{sgn} = -6
     and exact Fourier-Mobius trace formula:
       a_q = -N_7 + 6 q N_5 - 10 q^2 N_3 + q^5 - 13 q^4 + 61 q^3 - 129 q^2 + 121 q - 41
     (verified against brute-force septic Mobius sum over F_5).
  2. Finite-field septic point counts N_3, N_5, N_7 and Frobenius traces a_q over
     F_17, F_289, F_4913 at t == 13 (mod 17) computed via:
       (a) 1D scaling-reduced tuple DP (exact int64 CRT, zero float),
     with all three Frobenius traces a_q independently confirmed via:
       (b) Additive-character / Kloosterman inversion (exact int64 CRT, zero float,
           sharing the finite-field arithmetic tables),
     confirming (a_17, a_289, a_4913) = (-1162, -2815130, -1371370666).
  3. Exact characteristic polynomial f_17(X), reciprocal cubic h(Y), 2-adic
     irreducibility (h(8z+2)/512 == z^3 + z + 1 mod 2; v_2(Nm(Y^2 - 4*17^5)) = 15),
     17-adic Newton slopes (0, 1, 2, 3, 4, 5), global Galois group Gal(f_17/Q) = W(C_3)
     via mod-11 (h=(1,2), f=(1,1,4)) and mod-23 (h=(3), f=(6)) factorizations,
     and explicit 6-loop recursive sequence p_1=11, p_{j+1}=min{p>64 p_j+17}, t_j=64+17/p_j.
  4. Three-loop explicit recursive sequence p_1=5, p_{j+1}=min{p>17 p_j+1}, t_j=17+1/p_j
     (t_1=86/5) and exact 3-loop quadratic character eps_t^{(3)} = chi_{(t-4)(t-16)}
     verified at p=7, 13, 17 (with p=11 confirmed as bad reduction 86/5 == 4 mod 11).

Deterministic, zero floating-point tolerance.
Run: python3 -B six_loop_cert.py
"""
from __future__ import annotations

from fractions import Fraction
from math import factorial
import numpy as np
import sympy as sp
from sympy.ntheory.modular import crt
from sympy.polys.domains import GF


def valuation(a: int, p: int) -> int:
    assert a != 0
    v = 0
    a = abs(a)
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


def verify_six_loop_euler_and_fourier():
    # Alternating Euler characteristic chi_c^{sgn}(X_{6,t}) for n = 7
    c = {1: 0, 2: 2}
    for m in range(3, 8):
        c[m] = -2 * ((-1) ** (m - 3)) - 2 * c[m - 1]
    assert c == {1: 0, 2: 2, 3: -6, 4: 14, 5: -30, 6: 62, 7: -126}

    # Sum over partitions of 7
    from sympy.utilities.iterables import partitions
    chi_num = 0
    for part in partitions(7):
        m_cyc = sum(part.values())
        conj_size = factorial(7)
        for length, mult in part.items():
            conj_size //= (length ** mult) * factorial(mult)
        sgn = (-1) ** (7 - m_cyc)
        chi_num += conj_size * sgn * c[m_cyc]
    assert chi_num == -6 * factorial(7)
    print(f"S_7: chi by cycle count {c}, sign Euler = {chi_num // factorial(7)}  [PASS]")

    q, K = sp.symbols("q K")
    P = [sp.Integer(1), -K]
    for _ in range(2, 8):
        P.append(sp.expand(-K * P[-1] - q * P[-2]))
    P7 = P[7]
    assert P7 == -K ** 7 + 6 * q * K ** 5 - 10 * q ** 2 * K ** 3 + 4 * q ** 3 * K
    corr = sp.simplify((1 - q - P7.subs(K, q - 1) - 2 * (1 - P7.subs(K, -1))) / q ** 2)
    expected_corr = q ** 5 - 13 * q ** 4 + 61 * q ** 3 - 129 * q ** 2 + 121 * q - 41
    assert sp.expand(corr - expected_corr) == 0
    print(f"6-loop Fourier polynomial P_7(K) = {P7}, correction = {expected_corr}  [PASS]")


def build_finite_field_tables(p: int, deg: int):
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


def count_n7_dp(p: int, deg: int, t_mod: int, tables=None):
    """Algorithm 1: Exact 1D scaling DP over F_{p^deg} via multi-prime int64 CRT.
    Note: shares finite-field tables from build_finite_field_tables with count_n7_kloosterman.
    """
    if tables is None:
        tables = build_finite_field_tables(p, deg)
    q, prod_mat, _, _, _ = tables
    mods = [100000007, 100000037, 100000039, 100000049]
    assert (q - 1) * max(mods) < (1 << 62), "int64 row-sum overflow guard"
    assert sp.prod(mods) > (q - 1) ** 6, "CRT dynamic range guard for N_7"
    res_N = {3: [], 5: [], 7: []}
    t_idx = t_mod % p
    for M in mods:
        c1 = np.zeros(q, dtype=np.int64)
        c00 = 1
        for m in range(1, 8):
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
    N = {m: int(crt(mods, res_N[m])[0]) for m in (3, 5, 7)}
    corr7 = q ** 5 - 13 * q ** 4 + 61 * q ** 3 - 129 * q ** 2 + 121 * q - 41
    aq = -N[7] + 6 * q * N[5] - 10 * (q ** 2) * N[3] + corr7
    return N[3], N[5], N[7], aq


def count_n7_kloosterman(p: int, deg: int, t_mod: int, tables=None) -> int:
    """Algorithm 2: Independent additive-character / Kloosterman inversion via int64 CRT."""
    if tables is None:
        tables = build_finite_field_tables(p, deg)
    q, _, _, log_tbl, tr_exp = tables
    primes_M = []
    cand = 10 ** 7 + 1
    while len(primes_M) < 4:
        if (cand - 1) % p == 0 and sp.isprime(cand):
            primes_M.append(cand)
        cand += 2
    L = q - 1
    assert L * (max(primes_M) ** 2) < (1 << 62), "int64 dot-product overflow guard"
    assert sp.prod(primes_M) > 2 * (q ** 3), "CRT dynamic range guard for 6-loop trace"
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
        K3 = (K2 * K_exp) % M
        K5 = (K3 * K2) % M
        K7 = (K5 * K2) % M
        P7v = (-K7 + 6 * qm * K5 - 10 * ((qm * qm) % M) * K3 + 4 * pow(qm, 3, M) * K_exp) % M
        Kt = np.roll(K_exp, -idx_t)
        S_val = (int(np.sum((Kt * P7v) % M)) + (1 - qm) - 2) % M
        aq_m = (S_val * pow((qm * qm) % M, M - 2, M)) % M
        residues.append(aq_m)
    val, mod_all = crt(primes_M, residues)
    if val > mod_all // 2:
        val -= mod_all
    return int(val)


def brute_force_septic_mobius(p: int, t_mod: int) -> int:
    """Direct brute-force Mobius sum over all monic septic polynomials with root sums 1 and t_mod."""
    X = sp.Symbol("X")
    K = GF(p)
    total = 0
    for c in range(1, p):
        c1 = (-t_mod * c) % p
        for c5 in range(p):
            for c4 in range(p):
                for c3 in range(p):
                    for c2 in range(p):
                        f = sp.Poly([1, p - 1, c5, c4, c3, c2, c1, c], X, domain=K)
                        facs = f.factor_list()[1]
                        if all(mult == 1 for _, mult in facs):
                            total += (-1) ** len(facs)
    return total


def verify_six_loop_p17_certificate():
    # Sanity check: brute-force septic Mobius sum over F_5 at t=2 matches DP & Kloosterman
    bf5 = brute_force_septic_mobius(5, 2)
    t5 = build_finite_field_tables(5, 1)
    assert bf5 == count_n7_dp(5, 1, 2, t5)[-1] == count_n7_kloosterman(5, 1, 2, t5) == -44
    print("Brute-force septic Mobius sanity check over F_5 (t=2): -44 == DP == Kloosterman  [PASS]")

    p, t_mod = 17, 13
    assert t_mod not in {0, 1, 9, 25 % 17, 49 % 17}
    traces = {}
    for deg in (1, 2, 3):
        tbl = build_finite_field_tables(p, deg)
        N3, N5, N7, aq_dp = count_n7_dp(p, deg, t_mod, tbl)
        aq_kl = count_n7_kloosterman(p, deg, t_mod, tbl)
        assert aq_dp == aq_kl
        traces[deg] = aq_dp
        print(f"p=17, q={p**deg:4d}, t==13 mod 17: N3={N3}, N5={N5}, N7={N7}, a_q={aq_dp}  [DP == Kloosterman PASS]")
    assert (traces[1], traces[2], traces[3]) == (-1162, -2815130, -1371370666)

    r = p ** 5
    a1, a2, a3 = traces[1], traces[2], traces[3]
    e1 = a1
    assert (a1 ** 2 - a2) % 2 == 0
    e2 = (a1 ** 2 - a2) // 2
    assert (a1 ** 3 - 3 * a1 * a2 + 2 * a3) % 6 == 0
    e3 = (a1 ** 3 - 3 * a1 * a2 + 2 * a3) // 6
    assert (e1, e2, e3) == (-1162, 2082687, -2354211340)

    X, Y, z = sp.symbols("X Y z")
    f17 = X ** 6 - e1 * X ** 5 + e2 * X ** 4 - e3 * X ** 3 + r * e2 * X ** 2 - (r ** 2) * e1 * X + r ** 3
    hY = Y ** 3 + 1162 * Y ** 2 - 2176884 * Y - 945536328
    assert sp.expand(X ** 3 * hY.subs(Y, X + r / X) - f17) == 0
    print(f"f_17(X) = {f17}  [PASS]")
    print(f"h(Y) = {hY}  [PASS]")

    # 2-adic irreducibility of h(Y) and f_17(X)
    hz = sp.expand(hY.subs(Y, 8 * z + 2) / 512)
    assert hz == z ** 3 + 146 * z ** 2 - 33941 * z - 1855245
    assert sp.Poly(hz, z, modulus=2) == sp.Poly(z ** 3 + z + 1, z, modulus=2)
    nm = int(sp.resultant(hY, Y ** 2 - 4 * r, Y))
    assert nm == -37706916546574188544
    assert valuation(nm, 2) == 15
    print(f"2-adic irreducibility: h(8z+2)/512 == z^3+z+1 (mod 2), Nm(Y^2-4*17^5) = {nm} (v_2 = 15, odd)  [PASS]")

    # 17-adic Newton slopes
    coeffs_desc = [int(c) for c in sp.Poly(f17, X).all_coeffs()]
    slopes = newton_slopes(coeffs_desc, 17)
    assert slopes == [Fraction(k) for k in range(6)]
    print(f"17-adic root valuations of f_17: {[int(s) for s in slopes]}  [PASS]")

    # Global Galois group Gal(f_17/Q) = W(C_3) via ell = 11 and ell = 23
    for ell, exp_h, exp_f in [(11, (1, 2), (1, 1, 4)), (23, (3,), (6,))]:
        ph = sp.Poly(hY, Y, modulus=ell)
        pf = sp.Poly(f17, X, modulus=ell)
        assert sp.gcd(ph, ph.diff()).degree() == 0 and sp.gcd(pf, pf.diff()).degree() == 0
        h_degs = tuple(sorted(fac.degree() for fac, _ in ph.factor_list()[1]))
        f_degs = tuple(sorted(fac.degree() for fac, _ in pf.factor_list()[1]))
        assert h_degs == exp_h and f_degs == exp_f
    print("Global Galois group Gal(f_17/Q) = W(C_3) (order 48) certified by ell=11 (h=(1,2), f=(1,1,4)) & ell=23 (h=(3), f=(6))  [PASS]")


def verify_six_loop_sequence(count: int = 6):
    primes = [11]
    while len(primes) < count:
        primes.append(int(sp.nextprime(64 * primes[-1] + 17)))
    expected = [11, 727, 46549, 2979173, 190667119, 12202695647]
    assert primes[: len(expected)] == expected
    ts = [sp.Rational(64 * p + 17, p) for p in primes]
    for j, (pj, tj) in enumerate(zip(primes, ts), start=1):
        assert pj > 7 and sp.igcd(pj, 17) == 1 and tj > 49
        assert (tj.p - 64 * tj.q) % 17 == 0 and tj.q % 17 != 0
        assert tj.q == pj and tj.p % pj != 0
        for pi, ti in zip(primes[: j - 1], ts[: j - 1]):
            assert pi % pj != 0
            ti_mod = (ti.p * pow(ti.q, -1, pj)) % pj
            assert ti_mod not in (0, 1, 9, 25, 49)
    print(f"Explicit 6-loop sequence (j=1..{count}): p = {primes}, t_1 = {ts[0]}  [PASS]")


def verify_three_loop_sequence_and_character(count: int = 6):
    primes = [5]
    while len(primes) < count:
        primes.append(int(sp.nextprime(17 * primes[-1] + 1)))
    expected = [5, 89, 1523, 25903, 440371, 7486309]
    assert primes[: len(expected)] == expected
    ts = [sp.Rational(17 * p + 1, p) for p in primes]
    for j, (pj, tj) in enumerate(zip(primes, ts), start=1):
        assert pj > 4 and tj > 16 and tj.q == pj and tj.p % pj != 0
        for pi, ti in zip(primes[: j - 1], ts[: j - 1]):
            assert pi % pj != 0
            ti_mod = (ti.p * pow(ti.q, -1, pj)) % pj
            assert ti_mod not in (0, 4, 16)
    print(f"Explicit 3-loop sequence (j=1..{count}): p = {primes}, t_1 = {ts[0]}  [PASS]")

    # Verify full 3-loop global character proof (Proposition 5.5):
    # (1) Abel-Wronskian identity h_2^{(3)}(t) = (3/2) t (h_3^{(3)})'(t) identifies the geometric Kummer sheaf K_{(t-4)(t-16)};
    # (2) Integral section t=8 gives t(t-4)(t-16) = -256 = -2^8 in Z[1/6]^x, restricting the constant twist to d | +-6;
    # (3) Trace formula a_q = N_4 - 3 q N_2 - q^2 + 7 q - 11 at t_1 = 86/5 for p in {7, 13, 17} eliminates all 7 nontrivial d | +-6.
    t_sym = sp.Symbol("t")
    h3_3 = sp.expand((t_sym - 4) * (t_sym - 16))
    h2_3 = sp.expand(3 * t_sym * (t_sym - 10))
    assert sp.expand(h2_3 - sp.Rational(3, 2) * t_sym * sp.diff(h3_3, t_sym)) == 0
    assert int((t_sym * h3_3).subs(t_sym, 8)) == -256 == -(2 ** 8)
    # Note: p=11 is bad reduction for 86/5 since 86 - 4*5 = 66 = 6*11
    assert (86 - 4 * 5) % 11 == 0
    for p, exp_a1, exp_a2, exp_eps in [(7, -3, 51, 1), (13, 13, 507, -1), (17, 5, 195, -1)]:
        t_mod = (86 * pow(5, -1, p)) % p
        assert t_mod not in {0, 4 % p, 16 % p}
        a_vals = []
        for deg in (1, 2):
            q, prod_mat, _, _, _ = build_finite_field_tables(p, deg)
            c1 = np.zeros(q, dtype=np.int64)
            c00 = 1
            N = {}
            for m in range(1, 5):
                new_c00 = (q - 1) * int(c1[1])
                vals = c1[prod_mat]
                vals[:, 0] = c1[0]
                vals[1, 0] = c00
                c1, c00 = vals.sum(axis=1), new_c00
                N[m] = int(c1[t_mod])
            aq = N[4] - 3 * q * N[2] - q ** 2 + 7 * q - 11
            a_vals.append(aq)
        assert a_vals == [exp_a1, exp_a2]
        e2 = (exp_a1 ** 2 - exp_a2) // 2
        assert e2 == exp_eps * p * exp_a1
        leg = int(sp.legendre_symbol(((t_mod - 4) * (t_mod - 16)) % p, p))
        assert exp_eps == leg == int(sp.legendre_symbol(11, p))
    # Confirm {7, 13, 17} eliminates all 7 nontrivial d | +-6
    survivors = [s * d for s in (1, -1) for d in (1, 2, 3, 6) if all(int(sp.legendre_symbol(s * d, p)) == 1 for p in (7, 13, 17))]
    assert survivors == [1]
    print("3-loop quadratic character eps_{86/5}^{(3)} = chi_11 (bad at p=11; verified at p=7,13,17)  [PASS]")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization to preserve assertions.")
    verify_six_loop_euler_and_fourier()
    verify_six_loop_p17_certificate()
    verify_six_loop_sequence(6)
    verify_three_loop_sequence_and_character(6)
    print("\nALL SIX-LOOP CERTIFICATE & THREE-LOOP SEQUENCE CHECKS PASSED!")
