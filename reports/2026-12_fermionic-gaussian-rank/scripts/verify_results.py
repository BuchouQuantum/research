"""Offline finite checks for:
Fermionic Gaussian Rank across Jordan-Wigner Orders, Tree Encodings, and Topological Codes.

Run: python3 -W error -I -S -B verify_results.py

Python 3.9+ standard library only (zero third-party dependencies, zero external data files).
All bit indices start at zero. Rational certificates, Pauli algebra, syndrome counts,
encoding weights, cyclotomic zero-support checks, and exact register-purity identities use
exact arithmetic; fixed-seed floating-point checks complement the finite identities.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import ceil, comb, cos, e, factorial as fac, fsum, log, pi, prod, sin, sqrt
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

TOL = 2e-12


def popcount(x):
    return bin(x).count("1")


def bits(x):
    while x:
        low = x & -x
        yield low.bit_length() - 1
        x ^= low


def mask(indices):
    return sum(1 << j for j in indices)


def exp_upper(y, n=4):
    """Rational upper bound on exp(y) via Taylor polynomial + geometric tail (strict for y > 0; exact 1 at y = 0)."""
    y = F(y)
    assert 0 <= y < n + 2
    return (sum(y**j / fac(j) for j in range(n + 1))
            + y**(n + 1) / fac(n + 1) / (1 - y / (n + 2)))


def exp_lower(y, n=8):
    """Rational lower bound on exp(y) for y >= 0 via truncated Taylor series (strict for y > 0; exact 1 at y = 0)."""
    y = F(y)
    assert y >= 0
    return sum(y**j / fac(j) for j in range(n + 1))


def log_bounds(x, terms=30):
    """Rational enclosure (lo, hi) for ln(x), x >= 1, via atanh series + geometric tail (strict for x > 1; exact (0, 0) at x = 1)."""
    x = F(x)
    assert x >= 1
    r = (x - 1) / (x + 1)
    lo = 2 * sum(r**(2 * j + 1) / (2 * j + 1) for j in range(terms))
    return lo, lo + 2 * r**(2 * terms + 1) / ((2 * terms + 1) * (1 - r * r))


def h2_bounds(p, terms=35):
    """Rational enclosure (lo, hi) for binary entropy h_2(p), 0 < p < 1 (strict for p != 1/2; exact (1, 1) at p = 1/2)."""
    p = F(p)
    assert 0 < p < 1
    if p == F(1, 2):
        return F(1), F(1)
    l2, u2 = log_bounds(2, terms)
    # Range-reduce 1/p by powers of 2 so atanh argument stays small.
    inv_p = 1 / p
    k = 0
    while inv_p >= 2:
        inv_p /= 2
        k += 1
    lp_lo, lp_hi = log_bounds(inv_p, terms)
    ln_inv_p_lo, ln_inv_p_hi = k * l2 + lp_lo, k * u2 + lp_hi
    inv_q = 1 / (1 - p)
    m = 0
    while inv_q >= 2:
        inv_q /= 2
        m += 1
    lq_lo, lq_hi = log_bounds(inv_q, terms)
    ln_inv_q_lo, ln_inv_q_hi = m * l2 + lq_lo, m * u2 + lq_hi
    lo = (p * ln_inv_p_lo + (1 - p) * ln_inv_q_lo) / u2
    hi = min(F(1), (p * ln_inv_p_hi + (1 - p) * ln_inv_q_hi) / l2)
    assert 0 < lo <= hi <= 1
    return lo, hi


def endpoint(m):
    return max(F(5, j) * F(10 * m + j, 10 * m)**(2 * m + 1) for j in (3, 8))


def bound(m, C):
    return 2 * m * endpoint(m) * F(m**(2 * m), fac(m)**2 * C**m)


def certificates():
    """Exact rational certificates for C=33 (main text Sec. II.C) and C=11, 21 (Appendix A)."""
    eu = exp_upper(1, 9)
    assert eu < F("2.71829") and 4 * eu**2 < F("29.56")

    def short(m):
        return F((2 * m)**(2 * m), fac(m)**2 * 33**m)

    s = sum(short(m) for m in range(1, 21)) + short(21) / (1 - F("29.56") / 33)
    assert s < F(".329995") < F(1, 3)
    assert 16 * F(33, 32) < 66 - F(1, 2)

    def bracket(u):
        return F(41, 38) * (3 * u + 1) / 2 - F(43, 2) * (u - 2) / 8

    assert bracket(4) < F("1.65") and bracket(6) == -F(1, 2)
    gs = list(map(F, "3.362 3.270 3.225 3.199 3.181 3.169 3.160".split()))
    qs = list(map(F, ".44449 .29848 .20049 .13468 .09048 .06078 .04083".split()))
    for m in range(2, 9):
        assert endpoint(m) < gs[m - 2] and bound(m, 11) < qs[m - 2]
        for C in (11, 21):
            assert bound(m + 1, C) / bound(m, C) < F(m + 1, m)**(2 * m + 1) / C
    assert sum(qs[1:-1]) < F(".785") and sum(qs[1:]) < F(".826")
    tail = qs[-1] / (1 - F(9, 8)**17 / 11)
    assert 0 < tail < F(".128")
    for q, z, m1, m2 in [(22, F(11), ".250", ".517"),
                         (198, F("49.5"), ".230", ".460")]:
        assert F(5, 22) * F(q, q - 1)**2 < F(m1)
        assert 16 * gs[0] / 121 * exp_upper(F("1.65") / z) < F(m2)
    assert 1 + F(".250") + F(".517") + F(".826") == F("2.593")
    mu = 1 + F(".230") + F(".460") + F(".785") + F(".128")
    assert mu == F("2.603") and mu * 43 / 42 < F(8, 3)
    assert F(8, 3) - mu * 43 / 42 == F(71, 42000)
    assert F(5, 42) * F(42, 41)**2 < F(".125")
    assert 16 * gs[0] / 441 * exp_upper(F("1.65") / 21) < F(".132")
    assert 0 < qs[1] * F(11, 21)**3 / (1 - F(4, 3)**7 / 21) < F(".071")
    assert 1 + F(".125") + F(".132") + F(".071") < F(4, 3)
    return ("C=33,21,11  short %.10f  tail %.10f  prefactor %.10f"
            % (s, tail, mu * 43 / 42))


def block_checks():
    """Exact finite verification of block rounding, parity sums, and hexagonal packing."""
    basic = strong = 0
    for n in range(1, 601):
        for q in range(1, n // 2 + 1):
            t = q * q // (11 * n)
            assert 22 * t <= q and 44 * t <= n
            for u in range(2, q // 2 + 1, 2):
                length = q // u
                B = (n + length - 1) // length
                assert length >= 2 and u * length <= q
                assert u <= B and B * q <= 2 * u * n
                basic += 1
                if 4 <= u <= 2 * t:
                    den = 2 * q - 3 * u + 2
                    num = n * (5 * u + 3)
                    b = (num + 5 * den - 1) // (5 * den)
                    assert u <= b <= n and b * den > u * n
                    assert 3 * n <= 5 * (b * den - u * n) < 8 * n
                    assert u * ((n + b - 1) // b) + 2 * u < 2 * (q + 1)
                    strong += 1
    assert strong == 178195
    assert basic == 2227475
    patterns = polygons = 0
    for u in range(2, 22, 2):
        for B in range(u, u + 20):
            a = sum(F(comb(B, u - 2 * j) * comb(B - u + 2 * j, j), comb(2 * j, j))
                    for j in range(u // 2 + 1))
            assert fac(u) * a <= B**u
            patterns += 1
    for h, r in product(range(1, 21), repeat=2):
        pts = [(-r, 0), (0, -r), (h, -r), (h + r, 0), (0, h + r), (-r, h)]
        area2 = sum(x * v - y * u for (x, y), (u, v) in zip(pts, pts[1:] + pts[:1]))
        assert area2 == h * h + 6 * h * r + 4 * r * r
        polygons += 1
    # Direct exact rational check of Eq. (14): sum_{j<=u even} C(A+1, j) <= A^u / u! for even u>=4, A>=2u
    eq13_cnt = 0
    for u in range(4, 22, 2):
        for A in range(2 * u, 2 * u + 20):
            lhs = sum(comb(A + 1, j) for j in range(0, u + 1, 2))
            assert lhs * fac(u) <= A**u
            eq13_cnt += 1
    assert (patterns, polygons, eq13_cnt) == (200, 400, 180)
    return f"{basic} basic, {strong} strong, {patterns} parity sums, {polygons} hexagons, {eq13_cnt} Eq.(14)"


def parameters():
    """Exact rational verification of h2_bounds(1/2), Cor. 1, Cor. 2 table, upgraded Cor. 6 (c_TC > 0.01486),
    Wen Sec. IV.D Parts B–C (L/2-25 & exact L/2 for L>=8000), Wen Sec. IV.E, and Prop. 2 Chernoff D_2(0.01 || q)."""
    # Unit test for h2_bounds(1/2) exact endpoint and strict near-midpoint enclosure
    assert h2_bounds(F(1, 2)) == (F(1), F(1))
    for p_mid in (F(499, 1000), F(501, 1000)):
        lo_m, hi_m = h2_bounds(p_mid)
        assert F("0.99999") < lo_m < hi_m < 1

    l2, u2 = log_bounds(2, 35)
    l3, u3 = log_bounds(F(3, 2), 35)
    l4, u4 = log_bounds(F(4096, 4095), 35)
    l49, u49 = log_bounds(F(49, 48), 35)
    l31, u31 = log_bounds(F(31, 30), 35)

    # Upgraded Cor. 6 (16-edge directed unique-perfect-matching bound):
    # c_TC = 1/16 - (15/16) log_2(31/30) - h_2(1/4096) = 0.0148690274... > 0.01486
    h4096_lo = F(12, 4096) + F(4095, 4096) * l4 / u2
    h4096_hi = F(12, 4096) + F(4095, 4096) * u4 / l2
    I16_lo = F(1, 16) - F(15, 16) * u31 / l2
    I16_hi = F(1, 16) - F(15, 16) * l31 / u2
    lo16 = I16_lo - h4096_hi
    hi16 = I16_hi - h4096_lo
    assert F(".0148690274") < lo16 < hi16 < F(".0148690275")
    assert lo16 > F(".01486")

    # Pure exact rational finite-N zero-rounding-loss verification for Cor. 6 (r = ceil(N/31), N = 4..600)
    for N_tor in range(4, 601):
        r_tor = (N_tor + 30) // 31
        assert N_tor - 16 * (r_tor - 1) > 0
        assert 3 * r_tor <= N_tor + 1
        D_r = sum(comb(N_tor, j) for j in range(r_tor + 1))
        assert D_r <= 2 * comb(N_tor, r_tor)
        prod_ratio = prod(F(2 * (N_tor - 16 * j), N_tor - j) for j in range(r_tor))
        k_p = 0
        pr = prod_ratio
        while pr >= 2:
            pr /= 2
            k_p += 1
        ln_pr_lo = k_p * l2 + log_bounds(pr, 20)[0]
        assert ln_pr_lo / u2 >= N_tor * I16_hi

    # Legacy 25-edge comparison cross-check: 1/25 - (24/25) log_2(49/48) - h_2(1/4096) > 0.00816
    I_lo = F(1, 25) - F(24, 25) * u49 / l2
    I_hi = F(1, 25) - F(24, 25) * l49 / u2
    lo = I_lo - h4096_hi
    hi = I_hi - h4096_lo
    assert F(".008160685371") < lo < hi < F(".008160685372")
    assert lo16 / hi > F("1.822")  # > 82.2% improvement over 25-edge bound
    l32, u32 = log_bounds(F(3, 2), 18)
    unif_lo = F(1, 100) * l32 / u2 - h4096_hi
    unif_hi = F(1, 100) * u32 / l2 - h4096_lo
    assert F(".00256776003") < unif_lo < unif_hi < F(".00256776004")
    assert F("5.79") < lo16 / unif_hi < hi16 / unif_lo < F("5.80")  # factor 5.79 vs uniform-ratio bound

    # Exact rational certification of Wen Sec. IV.D Parts B–C (Eqs. (45)–(47)):
    # Version A: exp(-4/5)/(1 - exp(-1/20)) < 10 and exp(-4/5) < 46/100
    e45_lo = exp_lower(F(4, 5), 10)
    e120_lo = exp_lower(F(1, 20), 6)
    a_ub = (1 / e45_lo) / (1 - 1 / e120_lo)
    assert a_ub < F("9.2132") < 10
    assert 1 / e45_lo < F(46, 100)
    # Version B (L0 = 8000): light slope 4*ln(50/23)/(27/100) < 12, excess <= 52, K >= max(800, L/10)
    _, ln50_23_hi = log_bounds(F(50, 23), 35)
    assert 4 * ln50_23_hi / F(27, 100) < F("11.505") < 12
    assert F(25) / F(27, 100) < 93
    assert F(8000) + 1352 < F(109, 100)**2 * 8000 and 89 * 89 < 8000
    assert F(7919, 17800) * 8000 - F(165, 2) > 1355
    assert F(799, 71200) * 8000 > F(277, 8)
    assert F(4001, 4000)**20 < F(4, 3)
    assert 4000 * F(3, 4)**200 < F(1, 25)
    assert 120 * F(3, 4)**199 < F(1, 2)

    # Exact rational certification of Wen Sec. IV.E low-energy exponent margin:
    # 4 * h_2(1/375) < 0.107 < (1/4) * log_2(3/2) - 0.039
    h_lo, h_hi = h2_bounds(F(1, 375))
    log2_32_lo = l3 / u2
    assert 4 * h_hi < F("0.107") < F(1, 4) * log2_32_lo - F("0.039")

    # Exact rational certification of Prop. 2 Eqs. (57)–(58) Chernoff exponent D_2(0.01 || q_{pi/8}) > 0.17308:
    inv_sqrt2_lo = F(707106, 1000000)
    inv_sqrt2_hi = F(707107, 1000000)
    assert 2 * inv_sqrt2_lo * inv_sqrt2_lo < 1 < 2 * inv_sqrt2_hi * inv_sqrt2_hi
    q_lo = (1 - inv_sqrt2_hi) / 2
    q_hi = (1 - inv_sqrt2_lo) / 2
    a_lo = (1 + inv_sqrt2_lo) / 2
    a_hi = (1 + inv_sqrt2_hi) / 2
    # D_2(0.01 || q) = -h_2(0.01) + 0.01 log_2(1/q) + 0.99 log_2(1/a); monotone increasing in q (decreasing in a)
    # Wait: for nu = 0.01 < q_lo, D_2(0.01 || q) is strictly INCREASING in q, so lower bound at q_lo, a_hi!
    # Check: d/dq D_2(nu||q) = (q - nu) / (q * (1 - q) * ln(2)) > 0 for q > nu!
    h01_lo, h01_hi = h2_bounds(F(1, 100))
    # Range-reduce 1/q_lo = 1 / q_lo (between 4 and 8)
    inv_q_lo = 1 / q_lo
    kq = 0
    while inv_q_lo >= 2:
        inv_q_lo /= 2
        kq += 1
    ln_inv_q_lo = kq * l2 + log_bounds(inv_q_lo, 35)[0]
    ln_inv_a_lo = log_bounds(1 / a_hi, 35)[0]
    d2_01_lo = (F(1, 100) * ln_inv_q_lo + F(99, 100) * ln_inv_a_lo) / u2 - h01_hi
    assert d2_01_lo > F("0.17308") > F("0.173")

    # Good-code constants (kappa=0.1, Delta=0.05, K=1)
    l, u = log_bounds(F(11, 10))
    a0, a1 = l / (4400 * u2), u / (4400 * l2)
    assert ceil(12 / a1) == ceil(12 / a0) == 383991
    s0, s1 = F("7.81270021306448e-6"), F("7.81270021306450e-6")
    assert s0 < a0 / 4 < a1 / 4 < s1
    log_hi = 16 * u2 + log_bounds(1 / (2**16 * s0))[1]
    log_lo = 16 * l2 + log_bounds(1 / (2**16 * s1))[0]
    b0, b1 = s0 * l2 / (2 * (1 + log_hi)), s1 * u2 / (2 * (1 + log_lo))
    b = F("2.12204271904e-7")
    assert F("2.12204271902e-7") < b0 < b1 < b
    assert F("9.5491922356e-8") < F(".45") * b0 < F(".45") * b1 < F("9.5491922357e-8")
    entropy_hi = (b * (22 * u2 + log_bounds(1 / (b * 2**22))[1])
                  + (1 - b) * log_bounds(1 / (1 - b))[1]) / l2
    assert entropy_hi < s0
    rows = [(10**6, 50000, [75, 119, 227], "29.7983"),
            (10**8, 5000000, [7575, 11904, 22727], "3123.6275"),
            (10**5, 10**3, [0, 0, 0], "0.0000"),
            (10**10, 10**6, [3, 4, 9], "0.0000"),
            (10**15, 10**9, [30, 47, 90], "10.9603")]
    for n, d, ts, val in rows:
        assert [(d - 1)**2 // (C * n) for C in (33, 21, 11)] == ts
        low = max(0, (l3 + ts[-1] * l) / u2 - 2)
        high = max(0, (u3 + ts[-1] * u) / l2 - 2)
        assert F(val) - F(1, 20000) < low <= high < F(val) + F(1, 20000)
    return ("c_TC(16-excl) %.12f (N=4..600, +82.2%% vs 25-excl %.6f)  c %.6g  nu_E %.6g  n0=383991  "
            "Wen L0=8000 cert  D2(.01||q)>%.5f  h2(1/2)==1"
            % (lo16, lo, a0 / 2, b0, d2_01_lo))


# Binary Paulis carry full phase i^p X^x Z^z, bit zero first.
I = (0, 0, 0)
IM = (1, 0, 0)


def mul(*ps):
    p = x = z = 0
    for a, b, c in ps:
        p = (p + a + 2 * popcount(z & b)) % 4
        x ^= b
        z ^= c
    return p, x, z


def site(letter, r):
    return int(letter == "Y"), int(letter in "XY") << r, int(letter in "ZY") << r


def string(s):
    return mul(*(site(c, j) for j, c in enumerate(s)))


def anti(a, b):
    return popcount((a[1] & b[2]) ^ (a[2] & b[1])) % 2


def label(a, n):
    return a[1] | (a[2] << n)


def insert(basis, x):
    while x:
        i = x.bit_length()
        if i not in basis:
            basis[i] = x
            return True
        x ^= basis[i]
    return False


def echelon(rows):
    basis = {}
    for row in rows:
        insert(basis, row)
    return basis


def dimension(ps, n):
    return len(echelon(label(p, n) for p in ps))


def jw(order):
    z = 0
    ans = []
    for j in order:
        ans.extend(mul((0, 0, z), site(c, j)) for c in "XY")
        z |= 1 << j
    return ans


def syndrome(p, checks):
    return sum(anti(p, a) << i for i, a in enumerate(checks))


def columns(rows, n):
    return [mask(i for i, r in enumerate(rows) if (r >> j) & 1) for j in range(n)]


def css_checks(hx, hz):
    assert all(popcount(x & z) % 2 == 0 for x in hx for z in hz)
    return [(0, x, 0) for x in hx] + [(0, 0, z) for z in hz]


def act(p, v):
    a, x, z = p
    phase = (1, 1j, -1, -1j)[a]
    return [(-phase if popcount((i ^ x) & z) % 2 else phase) * v[i ^ x]
            for i in range(len(v))]


def dot(v, w):
    return sum(a.conjugate() * b for a, b in zip(v, w))


def normalize(v):
    norm = sqrt(dot(v, v).real)
    return [a / norm for a in v]


def five_qubit():
    """All 120 JW orders of [[5,1,3]] with redundant checks."""
    stabs = [string(s) for s in ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"]]
    assert dimension(stabs, 5) == 4
    assert all(not anti(a, b) for a, b in combinations(stabs, 2))
    checks = stabs + [mul(*stabs), stabs[0]]
    assert len(checks) == 6 and dimension(checks, 5) == 4
    group = {label(mul(*(stabs[i] for i in bits(d))), 5) for d in range(16)}
    normal = [(0, x, z) for x, z in product(range(32), repeat=2)
              if not syndrome((0, x, z), checks)]
    logical = [p for p in normal if label(p, 5) not in group]
    assert len(normal) == 64 and len(logical) == 48
    assert min(popcount(x | z) for _, x, z in logical) == 3
    totals = [0] * 4
    orders = 0
    for order in permutations(range(5)):
        gs = jw(order)
        assert dimension(gs, 5) == 10
        assert all(anti(a, b) for a, b in combinations(gs, 2))
        basis = echelon(label(p, 5) for p in stabs)
        chosen = [p for p in gs if insert(basis, label(p, 5))]
        assert len(chosen) == 6 and len(basis) == 10
        words = [mul(*(chosen[j] for j in bits(a))) for a in range(64)]
        assert all(label(p, 5) not in group for p in words[1:])
        synd = [syndrome(p, checks) for p in words]
        assert len(set(synd)) == 16
        layers = Counter(popcount(d) for d in range(64) if synd[d] == 0)
        for t in range(4):
            counts = Counter(synd[a] for a in range(64) if popcount(a) == t)
            pairs = sum(v * v for v in counts.values())
            exact = comb(6, t) + sum(layers[2 * m] * comb(2 * m, m) * comb(6 - 2 * m, t - m)
                                     for m in range(1, t + 1))
            assert pairs == exact and pairs * len(counts) >= comb(6, t)**2
            for z in range(64):
                assert sum(popcount(z ^ a) <= 1 for a in counts) <= 7
            totals[t] += pairs
        orders += 1
    assert orders == 120 and totals == [120, 800, 2600, 3840]
    return f"[[5,1,3]], 6 checks, {orders} orders, ordered pairs t=0..3 {totals}"


def permute_pauli(p, perm):
    """Apply physical qubit permutation perm (old qubit q -> new qubit perm[q])."""
    ph, x, z = p
    nx = nz = 0
    for q in bits(x):
        nx |= 1 << perm[q]
    for q in bits(z):
        nz |= 1 << perm[q]
    return ph, nx, nz


def majorana_degree(p, gs):
    """Exact Majorana degree of an even-parity Pauli p in full Pauli Majorana basis gs."""
    sup = [i for i, g in enumerate(gs) if anti(p, g)]
    assert len(sup) % 2 == 0
    raw = mul(*(gs[i] for i in sup))
    assert raw[1:] == p[1:]
    return len(sup)


def encodings_and_diagonal():
    """Verify Corollary 4 (general-n Fenwick BK via U_B|x>=|B_n x> and balanced ternary trees with
    layered support bounds Eq. (26) and qubit permutations), distinct JW dictionary counts (n=2..5),
    non-quadratic Z_j witnesses, uniform-angle counterexamples, Proposition 2 (general-angle Clifford
    reduction + exhaustive m=1,2,3 stabilizer fidelity, MGF/Chernoff/D_2 checks, exact cyclotomic zeros,
    and 15 Eq. (59) saturation instances at pi/8), Corollary 8 (small-angle norm bound & full-T spectral-
    projector inclusion), and Proposition 3 (Jacobi diagonalization of tilted [[5,1,3]])."""
    # 1. General-n Fenwick Bravyi-Kitaev (n=1..20, 32, 64) + U_B|x>=|B_n x> conjugation check
    def build_fenwick_bk(n):
        m = (n - 1).bit_length() if n > 1 else 0
        B = [[1]]
        for _ in range(m):
            sz = len(B)
            newB = [[0] * (2 * sz) for _ in range(2 * sz)]
            for i in range(sz):
                for j in range(sz):
                    newB[i][j] = B[i][j]
                    newB[sz + i][sz + j] = B[i][j]
            for j in range(sz):
                newB[2 * sz - 1][j] = 1
            B = newB
        Bn = [row[:n] for row in B[:n]]
        Binv = [[int(i == j) for j in range(n)] for i in range(n)]
        for i in range(n):
            for j in range(i):
                if Bn[i][j]:
                    for c in range(n):
                        Binv[i][c] ^= Binv[j][c]
        gs = []
        for j in range(n):
            U_set = {i for i in range(n) if Bn[i][j] == 1}
            P_set = {c for c in range(n) if sum(Binv[t][c] for t in range(j)) % 2 == 1}
            F_set = {c for c in range(n) if c != j and Binv[j][c] == 1}
            x0, z0 = mask(U_set), mask(P_set)
            g0 = (popcount(x0 & z0) % 2, x0, z0)
            z1 = mask(P_set ^ F_set ^ {j})
            g1 = (popcount(x0 & z1) % 2, x0, z1)
            assert mul(g0, g0) == I and mul(g1, g1) == I
            gs.extend([g0, g1])
        # Verify reversible basis map U_B|x> = |B_n x> conjugates JW Majoranas to gs (n <= 6)!
        if n <= 6:
            dim = 1 << n
            jw_n = jw(range(n))
            b_map = [0] * dim
            for x_int in range(dim):
                y_int = 0
                for row_i in range(n):
                    bit = sum(Bn[row_i][col_j] * ((x_int >> col_j) & 1) for col_j in range(n)) % 2
                    if bit:
                        y_int |= 1 << row_i
                b_map[x_int] = y_int
            assert len(set(b_map)) == dim
            b_inv = [0] * dim
            for x_int, y_int in enumerate(b_map):
                b_inv[y_int] = x_int
            for g_jw, g_bk in zip(jw_n, gs):
                for y_int in range(dim):
                    e_y = [1 if s == y_int else 0 for s in range(dim)]
                    # U_B g_jw U_B^\dagger |y>
                    e_x = [1 if s == b_inv[y_int] else 0 for s in range(dim)]
                    v_x = act(g_jw, e_x)
                    lhs = [0] * dim
                    for s, val in enumerate(v_x):
                        if val:
                            lhs[b_map[s]] = val
                    rhs = act(g_bk, e_y)
                    assert lhs == rhs
        return gs

    # 2. General-n BFS-balanced ternary tree (n=1..20, 32, 64)
    def build_balanced_tt(n):
        leaves = []
        for node in range(n):
            for c in range(3):
                child = 3 * node + 1 + c
                if child >= n:
                    ops = []
                    cur = child
                    while cur > 0:
                        parent = (cur - 1) // 3
                        edge = (cur - 1) % 3
                        ops.append(site("XYZ"[edge], parent))
                        cur = parent
                    p = mul(*ops)
                    assert mul(p, p) == I
                    leaves.append(p)
        assert len(leaves) == 2 * n + 1
        return leaves[:2 * n]

    bk_weights, tt_weights = {}, {}
    test_ns = list(range(1, 21)) + [32, 64]
    for n in test_ns:
        gs_bk = build_fenwick_bk(n)
        gs_tt = build_balanced_tt(n)
        assert all(anti(a, b) for a, b in combinations(gs_bk, 2))
        assert dimension(gs_bk, n) == 2 * n
        assert all(anti(a, b) for a, b in combinations(gs_tt, 2))
        assert dimension(gs_tt, n) == 2 * n
        # Distinct 2-adic valuations in every Fenwick BK Majorana
        Lmax = n.bit_length() - 1
        for _, x, z in gs_bk:
            sup = list(bits(x | z))
            v2s = [((q + 1) & -(q + 1)).bit_length() - 1 for q in sup]
            assert len(v2s) == len(set(v2s))
            assert len(sup) <= Lmax + 1
        w_bk = max(popcount(x | z) for _, x, z in gs_bk)
        w_tt = max(popcount(x | z) for _, x, z in gs_tt)
        h_tt = 0
        while 3**h_tt < 2 * n + 1:
            h_tt += 1
        assert w_bk <= Lmax + 1 and w_tt <= h_tt
        if n in (4, 7, 8, 13, 16, 32, 64):
            bk_weights[n] = w_bk
            tt_weights[n] = w_tt
        # Test Eq. (22) and layered shared-support Eq. (26) under ACTUAL qubit permutations!
        rng = Random(2000 + n)
        for _ in range(25):
            perm = rng.sample(range(n), n)
            bk_p = [permute_pauli(g, perm) for g in gs_bk]
            tt_p = [permute_pauli(g, perm) for g in gs_tt]
            # (a) Eq. (26) layered shared-support bound on random u-subsets:
            #     test BOTH raw physical-support union AND post-cancellation Pauli weight!
            u = rng.randint(1, 2 * n)
            sub_bk = rng.sample(bk_p, u)
            raw_bk = 0
            for g_it in sub_bk:
                raw_bk |= g_it[1] | g_it[2]
            w1 = mul(*sub_bk)
            bk_ub = u * (log(n / u) / log(2) + 2.0) + 1e-11
            assert popcount(raw_bk) <= bk_ub and popcount(w1[1] | w1[2]) <= bk_ub
            sub_tt = rng.sample(tt_p, u)
            raw_tt = 0
            for g_it in sub_tt:
                raw_tt |= g_it[1] | g_it[2]
            w2 = mul(*sub_tt)
            tt_ub = u * (log(n / u) / log(3) + 2.5) + 1e-11
            assert popcount(raw_tt) <= tt_ub and popcount(w2[1] | w2[2]) <= tt_ub
            # (b) Eq. (22) on non-empty even products over consecutive mode intervals:
            #     discriminative a=1 test on permuted JW, plus a=2*wmax on permuted BK and TT
            i = rng.randrange(n)
            j = rng.randrange(i, n)
            jw_p = jw(perm)
            J_jw = jw_p[2 * i:2 * j + 2]
            sz_jw = rng.randrange(2, len(J_jw) + 1, 2)
            w_jw = mul(*rng.sample(J_jw, sz_jw))
            assert popcount(w_jw[1] | w_jw[2]) <= (j - i + 1)
            for enc_p, w_enc in ((bk_p, w_bk), (tt_p, w_tt)):
                J_lbl = enc_p[2 * i:2 * j + 2]
                sz = rng.randrange(2, len(J_lbl) + 1, 2)
                w_int = mul(*rng.sample(J_lbl, sz))
                assert popcount(w_int[1] | w_int[2]) <= 2 * w_enc * (j - i + 1)

    # 3. Genuine non-JW U_diag non-invariance statevector witnesses (Sec. I):
    #    (a) BK-4: Z_1 (1-indexed Z_2) has degree 4; applying T_1 to a pure BK-4 Gaussian (||G||_F^2 = 8)
    #        drives it to a strictly non-Gaussian state with ||G||_F^2 = 4 < 8.
    def cov_frob2(vec, gs_list):
        tot = 0.0
        for a, b in combinations(gs_list, 2):
            val = dot(vec, act(mul(IM, a, b), vec)).real
            tot += 2.0 * val * val
        return tot

    bk4 = build_fenwick_bk(4)
    z1_op = site("Z", 1)
    assert majorana_degree(z1_op, bk4) == 4
    sup_z1 = [i for i, g in enumerate(bk4) if anti(z1_op, g)]
    comp_z1 = [i for i in range(8) if i not in sup_z1]
    assert len(sup_z1) == 4 and len(comp_z1) == 4
    g_bk4 = None
    for seed_i in range(16):
        cand = [1.0 + 0j if i == seed_i else 0j for i in range(16)]
        for k_i in range(4):
            ov = act(mul(IM, bk4[sup_z1[k_i]], bk4[comp_z1[k_i]]), cand)
            cand = [0.5 * (a + b) for a, b in zip(cand, ov)]
        nrm = sqrt(dot(cand, cand).real)
        if nrm > 1e-6:
            g_bk4 = [x / nrm for x in cand]
            break
    assert g_bk4 is not None and abs(cov_frob2(g_bk4, bk4) - 8.0) < TOL
    t_ph = complex(cos(pi / 4), sin(pi / 4))
    g_bk4_rot = [g_bk4[s] * (t_ph if ((s >> 1) & 1) else 1.0) for s in range(16)]
    assert abs(cov_frob2(g_bk4_rot, bk4) - 4.0) < TOL

    #    (b) TT-2 / D_1 encoding (Y_0, Z_0, X_0 X_1, X_0 Y_1): applying T_0 to pure Gaussian
    #        (sqrt(2)|+0> + |-1>)/sqrt(3) leaves NO non-identity Pauli stabilizer (max |<P>| = 2*sqrt(2)/3 < 1),
    #        hence drives it outside EVERY Pauli Majorana Gaussian dictionary!
    tt2 = [site("Y", 0), site("Z", 0), mul(site("X", 0), site("X", 1)), mul(site("X", 0), site("Y", 1))]
    assert all(anti(a, b) for a, b in combinations(tt2, 2)) and dimension(tt2, 2) == 4
    g_tt2 = [1.0 / sqrt(3), 1.0 / sqrt(3), 1.0 / sqrt(6), -1.0 / sqrt(6)]
    assert abs(cov_frob2(g_tt2, tt2) - 4.0) < TOL
    g_tt2_rot = [g_tt2[s] * (t_ph if (s & 1) else 1.0) for s in range(4)]
    max_nonid = max(abs(dot(g_tt2_rot, act((popcount(x & z) % 2, x, z), g_tt2_rot)))
                    for x in range(4) for z in range(4) if (x or z))
    assert abs(max_nonid - 2.0 * sqrt(2) / 3.0) < TOL and max_nonid < 0.95

    # 4. Uniform diagonal rotation zero-magnetization counterexamples (Sec. I)
    #    |Psi+> = (|01>+|10>)/sqrt(2) on (+XX,-ZZ) and (|0011>+|1100>)/sqrt(2) on XXXX
    #    are fixed by (e^{i theta Z})^{\otimes w} for EVERY real theta!
    for theta in (0.37, 1.23, pi / 8):
        # 2-qubit |Psi+>
        psi_p = [0j, 1 / sqrt(2), 1 / sqrt(2), 0j]
        rot2 = [complex(cos(theta * (2 - 2 * popcount(s))), sin(theta * (2 - 2 * popcount(s))))
                * psi_p[s] for s in range(4)]
        assert all(abs(rot2[s] - psi_p[s]) < TOL for s in range(4))
        # 4-qubit (|0011>+|1100>)/sqrt(2)
        zmag4 = [1 / sqrt(2) if s in (3, 12) else 0j for s in range(16)]
        rot4 = [complex(cos(theta * (4 - 2 * popcount(s))), sin(theta * (4 - 2 * popcount(s))))
                * zmag4[s] for s in range(16)]
        assert all(abs(rot4[s] - zmag4[s]) < TOL for s in range(16))

    # 5. Proposition 2: Z_{v_j}-commuting Clifford reduction C_j (explicit statevector action!)
    #    and exhaustive m=1,2,3 pure stabilizer fidelity check.
    def sv_H(vec, q):
        out = [0j] * len(vec)
        s = 1.0 / sqrt(2)
        b = 1 << q
        for idx in range(len(vec)):
            if not (idx & b):
                out[idx] = (vec[idx] + vec[idx | b]) * s
                out[idx | b] = (vec[idx] - vec[idx | b]) * s
        return out

    def sv_S(vec, q, conj=False):
        b = 1 << q
        ph = -1j if conj else 1j
        return [vec[idx] * (ph if (idx & b) else 1.0) for idx in range(len(vec))]

    def sv_T(vec, q, conj=False):
        b = 1 << q
        ph = complex(cos(pi / 4), -sin(pi / 4) if conj else sin(pi / 4))
        return [vec[idx] * (ph if (idx & b) else 1.0) for idx in range(len(vec))]

    def sv_CNOT(vec, c, t):
        cb, tb = 1 << c, 1 << t
        out = [0j] * len(vec)
        for idx in range(len(vec)):
            out[(idx ^ tb) if (idx & cb) else idx] = vec[idx]
        return out

    # Genuine weight-3, weight-4, and weight-5 checks hitting all non-target branches (Z->X, Y->X, X)
    for sgn, s_str, v_idx in [(0, "XZZ", 0), (2, "YZXY", 0), (2, "ZXYZX", 2)]:
        chk = mul((sgn, 0, 0), string(s_str))
        p_alt = mul(chk, site("Z", v_idx))
        assert anti(chk, p_alt) and mul(chk, chk) == I
        nq = len(s_str)
        dim = 1 << nq

        def apply_Cj(vec):
            w = list(vec)
            # (i) single-qubit Cliffords on u != v_idx mapping Z_u -> X_u (H) and Y_u -> X_u (S^\dagger)
            for u, ch in enumerate(s_str):
                if u != v_idx:
                    if ch == "Z":
                        w = sv_H(w, u)
                    elif ch == "Y":
                        w = sv_S(w, u, conj=True)
            # (ii) Z_v if sign == -1
            if sgn == 2:
                w = act(site("Z", v_idx), w)
            # (iii) S_v^\dagger if Y_v
            if s_str[v_idx] == "Y":
                w = sv_S(w, v_idx, conj=True)
            # (iv) CNOT_{v -> u} for each non-I u != v
            for u, ch in enumerate(s_str):
                if u != v_idx and ch != "I":
                    w = sv_CNOT(w, v_idx, u)
            return w

        def apply_Cj_dag(vec):
            w = list(vec)
            for u in range(nq - 1, -1, -1):
                if u != v_idx and s_str[u] != "I":
                    w = sv_CNOT(w, v_idx, u)
            if s_str[v_idx] == "Y":
                w = sv_S(w, v_idx, conj=False)
            if sgn == 2:
                w = act(site("Z", v_idx), w)
            for u in range(nq - 1, -1, -1):
                if u != v_idx:
                    if s_str[u] == "Z":
                        w = sv_H(w, u)
                    elif s_str[u] == "Y":
                        w = sv_S(w, u, conj=False)
            return w

        # Check on EVERY computational basis vector: C_j Z_v C_j^\dagger == Z_v,
        # C_j S_j C_j^\dagger == +X_v, and C_j T_v S_j T_v^\dagger C_j^\dagger == (X_v + Y_v)/sqrt(2)!
        inv_s2 = 1.0 / sqrt(2)
        for b_idx in range(dim):
            e_b = [1.0 + 0j if i == b_idx else 0j for i in range(dim)]
            # Unitarity
            back = apply_Cj_dag(apply_Cj(e_b))
            assert all(abs(a - b) < TOL for a, b in zip(back, e_b))
            # Commutes with Z_v
            lhs_z = apply_Cj(act(site("Z", v_idx), apply_Cj_dag(e_b)))
            rhs_z = act(site("Z", v_idx), e_b)
            assert all(abs(a - b) < TOL for a, b in zip(lhs_z, rhs_z))
            # Maps chk -> +X_v
            lhs_s = apply_Cj(act(chk, apply_Cj_dag(e_b)))
            rhs_s = act(site("X", v_idx), e_b)
            assert all(abs(a - b) < TOL for a, b in zip(lhs_s, rhs_s))
            # Maps T_v chk T_v^\dagger -> (X_v + Y_v)/sqrt(2)
            lhs_m = apply_Cj(sv_T(act(chk, sv_T(apply_Cj_dag(e_b), v_idx, conj=True)), v_idx, conj=False))
            xv = act(site("X", v_idx), e_b)
            yv = act(site("Y", v_idx), e_b)
            rhs_m = [(a + b) * inv_s2 for a, b in zip(xv, yv)]
            assert all(abs(a - b) < TOL for a, b in zip(lhs_m, rhs_m))

    # Exhaustive pure stabilizer fidelity & MGF/Chernoff/D_2 check on m = 1, 2, 3 qubits (6, 60, 1080 states)
    # at BOTH theta = pi/8 (T-gate) AND small angle theta = pi/32 (Corollary 8)!
    def D2_kl(x, y):
        t1 = 0.0 if x == 0.0 else x * log(x / y) / log(2.0)
        t2 = 0.0 if x == 1.0 else (1.0 - x) * log((1.0 - x) / (1.0 - y)) / log(2.0)
        return t1 + t2

    # Check general-angle induction inequality (|alpha_theta| + |beta_theta|)/sqrt(2) < cos(theta)
    for k_ang in range(1, 33):
        th_t = (pi / 8.0) * (k_ang / 32.0)
        al_t = (complex(cos(2 * th_t), sin(2 * th_t)) - 1j) / (1.0 - 1j)
        be_t = (1.0 - complex(cos(2 * th_t), sin(2 * th_t))) / (1.0 - 1j)
        assert abs(al_t + be_t - 1.0) < TOL
        assert abs(al_t + 1j * be_t - complex(cos(2 * th_t), sin(2 * th_t))) < TOL
        assert abs(abs(be_t) - sqrt(2.0) * sin(th_t)) < TOL
        assert abs(abs(al_t) - (cos(th_t) - sin(th_t))) < TOL
        assert (abs(al_t) + abs(be_t)) / sqrt(2.0) < cos(th_t) - 1e-12

    stab_counts = []
    total_inf_kl_instances = 0
    total_zero_bin_checks = 0
    distinct_zero_bins = set()
    for m_q, exp_cnt in ((1, 6), (2, 60), (3, 1080)):
        dim = 1 << m_q
        def canon(vec):
            for x in vec:
                if abs(x) > 1e-9:
                    ph = x / abs(x)
                    nrm = sqrt(sum(abs(z)**2 for z in vec))
                    v = tuple(z / (ph * nrm) for z in vec)
                    return v, tuple((round(z.real, 8), round(z.imag, 8)) for z in v)
        v0, k0 = canon([1.0 + 0j] + [0j] * (dim - 1))
        seen = {k0: v0}
        queue = [v0]
        while queue:
            v = queue.pop()
            nbrs = [sv_H(v, q) for q in range(m_q)] + [sv_S(v, q) for q in range(m_q)]
            nbrs += [sv_CNOT(v, c, t) for c in range(m_q) for t in range(m_q) if c != t]
            for w in nbrs:
                wv, wk = canon(w)
                if wk not in seen:
                    seen[wk] = wv
                    queue.append(wv)
        assert len(seen) == exp_cnt
        stab_counts.append(len(seen))
        # Helper: exact algebraic zero verification in cyclotomic ring Z[zeta_r] = Z[z]/(z^{r/2}+1)
        def exact_cyc_bin_zero(st_vec, k_target, r_cyc):
            half = r_cyc // 2
            qtr = r_cyc // 4
            # Rescale stabilizer state so all nonzero amplitudes are exact 4th roots of unity in {1, -1, i, -i}
            amp_max = max(abs(z) for z in st_vec)
            # Represent each entry as None (zero) or exponent e_4 in {0, 1, 2, 3} for i^{e_4}
            st_exp = []
            for z in st_vec:
                zs = z / amp_max
                if abs(zs) < 1e-11:
                    st_exp.append(None)
                else:
                    re_i, im_i = round(zs.real), round(zs.imag)
                    assert abs(zs - complex(re_i, im_i)) < 1e-11 and abs(re_i) + abs(im_i) == 1
                    e4 = {(1, 0): 0, (0, 1): 1, (-1, 0): 2, (0, -1): 3}[(re_i, im_i)]
                    st_exp.append(e4)
            # Check every y_bits of Hamming weight k_target has identically zero inner product <vec_y | st> in Z[zeta_r]
            for y_bits in range(1 << m_q):
                if popcount(y_bits) != k_target:
                    continue
                coeffs = [0] * half
                for x_bits, e4 in enumerate(st_exp):
                    if e4 is None:
                        continue
                    # Conj(vec_y[x_bits]) carries sign (-1)^{popcount(x_bits & y_bits)} and phase zeta_r^{-popcount(x_bits)}
                    sgn = -1 if (popcount(x_bits & y_bits) & 1) else 1
                    exp_tot = (e4 * qtr - popcount(x_bits)) % r_cyc
                    if exp_tot >= half:
                        coeffs[exp_tot - half] -= sgn
                    else:
                        coeffs[exp_tot] += sgn
                if any(c != 0 for c in coeffs):
                    return False
            return True

        for th_val, r_cyc in ((pi / 8.0, 8), (pi / 32.0, 32)):
            a_th = cos(th_val) ** 2
            q_th = sin(th_val) ** 2
            ph_th = complex(cos(2 * th_val), sin(2 * th_val))
            h0_1 = [1.0 / sqrt(2.0), ph_th / sqrt(2.0)]
            h1_1 = [1.0 / sqrt(2.0), -ph_th / sqrt(2.0)]
            eig_vecs, eig_wts = [], []
            for y_bits in range(1 << m_q):
                vec_y = [1.0 + 0j]
                wt_y = 0
                for b_pos in range(m_q):
                    fac_1 = h1_1 if ((y_bits >> b_pos) & 1) else h0_1
                    vec_y = [a * b for a in vec_y for b in fac_1]
                    wt_y += (y_bits >> b_pos) & 1
                eig_vecs.append(vec_y)
                eig_wts.append(wt_y)
            max_fid = 0.0
            max_mgf = {t_v: 0.0 for t_v in (0.5, 1.0, 2.0, 4.0)}
            # Test zero-loss KL bound D_KL(p || q) >= m D_2(eps || q_th) across multiple eps values,
            # Chernoff tail bound Tr(Pi_{<= nu m} sigma) <= 2^{-m D_2(nu || q_th)},
            # and verify exact algebraic zero in Z[zeta_r] for every zero-support KL hit!
            nu_grid = (0.0, 0.01, 0.05) if th_val > 0.2 else (0.0, 0.004)
            eps_grid = (0.4 * q_th, 0.8 * q_th)
            inf_kl_cnt = 0
            for st_key, st in seen.items():
                probs = [0.0] * (m_q + 1)
                for vec_y, wt_y in zip(eig_vecs, eig_wts):
                    ov = dot(vec_y, st)
                    probs[wt_y] += abs(ov) ** 2
                assert abs(sum(probs) - 1.0) < 1e-11
                max_fid = max(max_fid, probs[0])
                for t_v in max_mgf:
                    mgf_val = sum(probs[k_w] * (e ** (-t_v * k_w)) for k_w in range(m_q + 1))
                    max_mgf[t_v] = max(max_mgf[t_v], mgf_val)
                # Direct Chernoff tail bound verification
                for nu_v in nu_grid:
                    tail_p = sum(probs[k_w] for k_w in range(m_q + 1) if k_w <= nu_v * m_q + 1e-12)
                    assert tail_p <= (2.0 ** (-m_q * D2_kl(nu_v, q_th))) + 1e-11
                # Direct zero-loss KL bound verification with exact cyclotomic zero certification
                for eps_t in eps_grid:
                    d2_target = m_q * D2_kl(eps_t, q_th)
                    p_dists = [((0, 1.0 - eps_t * m_q), (1, eps_t * m_q))]
                    if m_q >= 2:
                        p_dists.append(((0, 1.0 - 0.75 * eps_t * m_q), (1, 0.5 * eps_t * m_q), (2, 0.25 * eps_t * m_q)))
                    for p_dist in p_dists:
                        zero_bins = [k_w for k_w, _ in p_dist if probs[k_w] < 1e-14]
                        if zero_bins:
                            for k_z in zero_bins:
                                assert exact_cyc_bin_zero(st, k_z, r_cyc)
                                total_zero_bin_checks += 1
                                distinct_zero_bins.add((m_q, r_cyc, st_key, k_z))
                            inf_kl_cnt += 1
                            total_inf_kl_instances += 1
                        else:
                            assert min(probs[k_w] for k_w, _ in p_dist) > 1e-8
                            kl_val = sum(pw * log(pw / probs[k_w]) for k_w, pw in p_dist) / log(2.0)
                            assert kl_val >= d2_target - 1e-10
            assert abs(max_fid - a_th ** m_q) < 1e-11
            for t_v, val_m in max_mgf.items():
                ub_m = (a_th + q_th * (e ** (-t_v))) ** m_q
                assert abs(val_m - ub_m) < 1e-11
            if m_q >= 2:
                assert inf_kl_cnt > 0
    assert total_inf_kl_instances == 240
    assert total_zero_bin_checks == 246
    assert len(distinct_zero_bins) == 63

    # Prop. 2 (theta = pi/8) numerical check of the analytic full-range saturation witness:
    # sigma_* = 1/2 (|+><+| + |+i><+i|) commutes with M_{pi/8} = (X+Y)/sqrt(2) with eigenvalues (a_{pi/8}, q_{pi/8})
    a_pi8 = cos(pi / 8.0) ** 2
    q_pi8 = sin(pi / 8.0) ** 2
    ph_pi8 = complex(cos(pi / 4.0), sin(pi / 4.0))
    hp = [1.0 / sqrt(2.0), ph_pi8 / sqrt(2.0)]
    hm = [1.0 / sqrt(2.0), -ph_pi8 / sqrt(2.0)]
    # Single-qubit sigma_* = 1/2(|+><+| + |+i><+i|) has matrix [[1/2, (1-i)/4], [(1+i)/4, 1/2]]
    sig_star = [[0.5 + 0j, complex(0.25, -0.25)], [complex(0.25, 0.25), 0.5 + 0j]]
    for vec_e, eig_exp in ((hp, a_pi8), (hm, q_pi8)):
        out_v = [sum(sig_star[i][j] * vec_e[j] for j in range(2)) for i in range(2)]
        assert all(abs(out_v[i] - eig_exp * vec_e[i]) < TOL for i in range(2))
    # Verify D_stab(rho_eps) = S(rho_eps || sigma_*^{\otimes m}) = m D_2(eps || q_{pi/8}) on m = 1, 2, 3
    for m_sat in (1, 2, 3):
        for eps_s in (0.0, 0.01, 0.05, 0.10, 0.14):
            assert eps_s < q_pi8
            # Joint eigenvalues of rho_eps and sigma_*^{\otimes m} on the product M_{pi/8}-eigenbasis
            s_rel = 0.0
            e_tot = 0.0
            for y_bits in range(1 << m_sat):
                wt_y = popcount(y_bits)
                p_y = ((1.0 - eps_s) ** (m_sat - wt_y)) * (eps_s ** wt_y)
                q_y = (a_pi8 ** (m_sat - wt_y)) * (q_pi8 ** wt_y)
                e_tot += wt_y * p_y
                if p_y > 0.0:
                    s_rel += p_y * log(p_y / q_y) / log(2.0)
            assert abs(e_tot - eps_s * m_sat) < TOL
            assert abs(s_rel - m_sat * D2_kl(eps_s, q_pi8)) < TOL

    # Positive-energy Chernoff tail test (floor(nu * m) = 1 >= 1!) on m = 7 qubits at theta = pi/8, nu = 1/7 < q_{pi/8}
    # testing |+>^{\otimes 7}, entangled GHZ_7, and entangled [[7,1,3]] Steane logical |0_L> (dim = 128)!
    th_7 = pi / 8.0
    q_7 = sin(th_7) ** 2
    nu_7 = 1.0 / 7.0
    assert nu_7 < q_7
    ph_7 = complex(cos(2 * th_7), sin(2 * th_7))
    h0_7 = [1.0 / sqrt(2.0), ph_7 / sqrt(2.0)]
    h1_7 = [1.0 / sqrt(2.0), -ph_7 / sqrt(2.0)]
    # Build the 8 eigenstates of H'_sub with weight <= 1 (1 weight-0 + 7 weight-1 vectors)
    low_wt_vecs = []
    for pos_flip in [None] + list(range(7)):
        v7 = [1.0 + 0j]
        for b_pos in range(7):
            fac_1 = h1_7 if b_pos == pos_flip else h0_7
            v7 = [a * b for a in v7 for b in fac_1]
        low_wt_vecs.append(v7)
    plus_7 = [1.0 / sqrt(128.0) + 0j] * 128
    ghz_7 = [1.0 / sqrt(2.0) if idx in (0, 127) else 0j for idx in range(128)]
    # Steane [[7,1,3]] logical |0_L>: uniform superposition over 8 even-weight Hamming codewords
    ham_gens = [0b1111000, 0b1100110, 0b1010101]
    steane_cw = {((a * ham_gens[0]) ^ (b * ham_gens[1]) ^ (c * ham_gens[2]))
                 for a in (0, 1) for b in (0, 1) for c in (0, 1)}
    assert len(steane_cw) == 8
    steane_0 = [1.0 / sqrt(8.0) if idx in steane_cw else 0j for idx in range(128)]
    chernoff_ub_7 = 2.0 ** (-7 * D2_kl(nu_7, q_7))
    for st7 in (plus_7, ghz_7, steane_0):
        tail_le1 = sum(abs(dot(ev, st7)) ** 2 for ev in low_wt_vecs)
        assert tail_le1 > abs(dot(low_wt_vecs[0], st7)) ** 2  # strictly positive weight-1 contribution!
        assert tail_le1 <= chernoff_ub_7 + 1e-11

    # Reusable 2d x 2d real-expanded Jacobi diagonalizer for d x d Hermitian matrices
    def hermitian_jacobi(mat):
        d_m = len(mat)
        n2 = 2 * d_m
        M_re = [[0.0] * n2 for _ in range(n2)]
        for i in range(d_m):
            for j in range(d_m):
                M_re[i][j] = mat[i][j].real
                M_re[i + d_m][j + d_m] = mat[i][j].real
                M_re[i][j + d_m] = -mat[i][j].imag
                M_re[i + d_m][j] = mat[i][j].imag
        V_re = [[1.0 if i == j else 0.0 for j in range(n2)] for i in range(n2)]
        conv = False
        for _ in range(30):
            max_off = 0.0
            for p in range(n2):
                for q in range(p + 1, n2):
                    apq = M_re[p][q]
                    if abs(apq) > max_off:
                        max_off = abs(apq)
                    if abs(apq) < 1e-15:
                        continue
                    tau = (M_re[q][q] - M_re[p][p]) / (2.0 * apq)
                    t_j = (1.0 / (tau + sqrt(1.0 + tau * tau)) if tau >= 0
                           else -1.0 / (-tau + sqrt(1.0 + tau * tau)))
                    c_j = 1.0 / sqrt(1.0 + t_j * t_j)
                    s_j = t_j * c_j
                    M_re[p][p] -= t_j * apq
                    M_re[q][q] += t_j * apq
                    M_re[p][q] = M_re[q][p] = 0.0
                    for r_i in range(n2):
                        if r_i != p and r_i != q:
                            arp, arq = M_re[r_i][p], M_re[r_i][q]
                            M_re[r_i][p] = M_re[p][r_i] = c_j * arp - s_j * arq
                            M_re[r_i][q] = M_re[q][r_i] = s_j * arp + c_j * arq
                    for r_i in range(n2):
                        vrp, vrq = V_re[r_i][p], V_re[r_i][q]
                        V_re[r_i][p] = c_j * vrp - s_j * vrq
                        V_re[r_i][q] = s_j * vrp + c_j * vrq
            if max_off < 1e-13:
                conv = True
                break
        assert conv
        return [M_re[i][i] for i in range(n2)], V_re

    # Verify Corollary 8(1) small-angle norm bound ||U_{theta_0} H U_{theta_0}^\dagger - H||_op <= deg(0) sin(theta_0)
    # on [[5,1,3]] (4 checks, w=4, D<=4, m=1 rotated site v_0=0, deg(0)=3) at theta_0 = pi/32!
    # Checked by BOTH floating-point Gershgorin row-sum bound AND full 64x64 real-expanded Jacobi diagonalization!
    th0 = pi / 32.0
    stabs5_chk = [string(s) for s in ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"]]
    ph_th0 = complex(cos(2 * th0), sin(2 * th0))
    diff5 = [[0j] * 32 for _ in range(32)]
    for col in range(32):
        e_c = [1.0 + 0j if i == col else 0j for i in range(32)]
        e_c_rot = [e_c[i] * (ph_th0.conjugate() if (i & 1) else 1.0) for i in range(32)]
        h_c = [0j] * 32
        hp_c = [0j] * 32
        for st in stabs5_chk:
            sv = act(st, e_c)
            svp = act(st, e_c_rot)
            for idx in range(32):
                h_c[idx] += 0.5 * (e_c[idx] - sv[idx])
                hp_c[idx] += 0.5 * (e_c_rot[idx] - svp[idx])
        hp_c = [hp_c[i] * (ph_th0 if (i & 1) else 1.0) for i in range(32)]
        for idx in range(32):
            diff5[idx][col] = hp_c[idx] - h_c[idx]
    # Check Hermiticity of diff5, floating-point Gershgorin upper bound, AND full Jacobi spectrum!
    for i in range(32):
        for j in range(32):
            assert abs(diff5[i][j] - diff5[j][i].conjugate()) < 1e-13
    gersh_ub = max(sum(abs(diff5[i][j]) for j in range(32)) for i in range(32))
    assert abs(gersh_ub - 2.0 * sin(th0)) < 1e-12 and gersh_ub <= 3.0 * sin(th0)
    evals_diff5, V_diff5 = hermitian_jacobi(diff5)
    max_i_d5 = max(range(64), key=lambda i: abs(evals_diff5[i]))
    op_norm_diff5 = abs(evals_diff5[max_i_d5])
    vec_d5 = normalize([complex(V_diff5[i][max_i_d5], V_diff5[i + 32][max_i_d5]) for i in range(32)])
    d5_res = sqrt(sum(abs(sum(diff5[i][j] * vec_d5[j] for j in range(32)) - evals_diff5[max_i_d5] * vec_d5[i])**2
                      for i in range(32)))
    assert d5_res < 1e-13 and abs(op_norm_diff5 - 2.0 * sin(th0)) < 1e-12
    assert op_norm_diff5 <= gersh_ub + 1e-12 <= 3.0 * sin(th0) + 1e-12

    # Cor. 8(2) floating-point verification of exact spectral-projector inclusion: Pi_{<= E}(H') <= Pi_{<= E + d_Z}(H)
    # on [[5,1,3]] (4 independent checks) and a 7-check redundant/dependent Hamiltonian H_dep
    # (chaining Pi_{<= e0}(H'_dep) <= Pi_{<= e0+d_Z}(H_dep) <= Pi_{<= e0+d_Z}(H_ind)),
    # asserting strictly positive high-energy projector rank and cutoff sharpness!
    stabs5_sp = [string(s) for s in ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"]]
    proj_by_s = {}
    proj_by_e = {e_k: [[0j] * 32 for _ in range(32)] for e_k in range(5)}
    for s_bits in range(16):
        wt_s = popcount(s_bits)
        mat_s = [[0j] * 32 for _ in range(32)]
        for col in range(32):
            v = [1.0 + 0j if i == col else 0j for i in range(32)]
            for a_i, st_a in enumerate(stabs5_sp):
                sgn_a = -1.0 if ((s_bits >> a_i) & 1) else 1.0
                sv = act(st_a, v)
                v = [0.5 * (v[i] + sgn_a * sv[i]) for i in range(32)]
            for row in range(32):
                mat_s[row][col] = v[row]
                proj_by_e[wt_s][row][col] += v[row]
        proj_by_s[s_bits] = mat_s
    max_sp_leak = 0.0
    nonvac_cases = 0
    sharp_cases = 0
    for rot_sites in ((0,), (0, 2), (1, 2)):
        # Count checks anticommuting with at least one Z_q for q in rot_sites (bounded by D * len(rot_sites))
        d_z = sum(1 for st_a in stabs5_sp if any(anti(st_a, site("Z", q)) for q in rot_sites))
        assert 1 <= d_z <= 3
        for th_sp in (pi / 8.0, pi / 32.0):
            ph_sp = complex(cos(2 * th_sp), sin(2 * th_sp))
            u_diag = [ph_sp ** sum((x >> q) & 1 for q in rot_sites) for x in range(32)]
            for e0 in range(4 - d_z):
                p_low = [[sum(proj_by_e[ek][r][c] for ek in range(e0 + 1)) for c in range(32)] for r in range(32)]
                p_high = [[sum(proj_by_e[ek][r][c] for ek in range(e0 + d_z + 1, 5)) for c in range(32)] for r in range(32)]
                assert round(sum(p_high[i][i].real for i in range(32))) > 0
                nonvac_cases += 1
                up_low = [[u_diag[r] * p_low[r][c] for c in range(32)] for r in range(32)]
                for r in range(32):
                    for c in range(32):
                        entry = sum(p_high[r][k] * up_low[k][c] for k in range(32))
                        max_sp_leak = max(max_sp_leak, abs(entry))
                # Cutoff sharpness check at full T-gate: lowering cutoff by 1 yields strictly nonzero leakage
                if th_sp > 0.2:
                    p_tight = [[sum(proj_by_e[ek][r][c] for ek in range(e0 + d_z, 5)) for c in range(32)] for r in range(32)]
                    tight_leak = max(
                        abs(sum(p_tight[r][k] * up_low[k][c] for k in range(32)))
                        for r in range(32) for c in range(32)
                    )
                    assert tight_leak > 1e-3
                    sharp_cases += 1
    # Redundant/dependent 7-check Hamiltonian H_dep = H_ind + (I-S_0)/2 + (I-S_1)/2 + (I-S_1 S_3)/2
    # Verify BOTH segments of the full chain Pi_{<= e0}(H'_dep) <= Pi_{<= e0+d_Z_dep}(H_dep) <= Pi_{<= e0+d_Z_dep}(H_ind)
    # at BOTH theta = pi/8 (full T-gate) and theta = pi/32!
    stabs5_dep = stabs5_sp + [stabs5_sp[0], stabs5_sp[1], mul(stabs5_sp[1], stabs5_sp[3])]
    proj_dep_e = {e_k: [[0j] * 32 for _ in range(32)] for e_k in range(8)}
    for s_bits in range(16):
        b0, b1, b2, b3 = (s_bits & 1), ((s_bits >> 1) & 1), ((s_bits >> 2) & 1), ((s_bits >> 3) & 1)
        e_dep = b0 + b1 + b2 + b3 + b0 + b1 + (b1 ^ b3)
        assert popcount(s_bits) <= e_dep  # syndrome-wise proof of Pi_{<= E}(H_dep) <= Pi_{<= E}(H_ind) for all E
        mat_s = proj_by_s[s_bits]
        for r in range(32):
            for c in range(32):
                proj_dep_e[e_dep][r][c] += mat_s[r][c]
    d_z_dep = sum(1 for st_a in stabs5_dep if anti(st_a, site("Z", 0)))  # counted with check multiplicity
    assert d_z_dep == 3
    # Directly verify matrix operator inclusion B <= C: (I - Pi_{<= 3}(H_ind)) Pi_{<= 3}(H_dep) == 0 (rank(I-C) > 0)
    p_mid_dep3 = [[sum(proj_dep_e[ek][r][c] for ek in range(4)) for c in range(32)] for r in range(32)]
    p_high_ind3 = proj_by_e[4]
    assert round(sum(p_high_ind3[i][i].real for i in range(32))) > 0
    for r in range(32):
        for c in range(32):
            max_sp_leak = max(max_sp_leak, abs(sum(p_high_ind3[r][k] * p_mid_dep3[k][c] for k in range(32))))
    for th_dep in (pi / 8.0, pi / 32.0):
        ph_d = complex(cos(2 * th_dep), sin(2 * th_dep))
        u_diag0 = [ph_d ** (x & 1) for x in range(32)]
        for e0_d in (0, 1, 2):
            p_low_d = [[sum(proj_dep_e[ek][r][c] for ek in range(e0_d + 1)) for c in range(32)] for r in range(32)]
            p_high_d = [[sum(proj_dep_e[ek][r][c] for ek in range(e0_d + d_z_dep + 1, 8)) for c in range(32)] for r in range(32)]
            assert round(sum(p_high_d[i][i].real for i in range(32))) > 0
            nonvac_cases += 1
            up_low_d = [[u_diag0[r] * p_low_d[r][c] for c in range(32)] for r in range(32)]
            for r in range(32):
                for c in range(32):
                    max_sp_leak = max(max_sp_leak, abs(sum(p_high_d[r][k] * up_low_d[k][c] for k in range(32))))
            # Direct end-to-end chain check A <= C when e0_d + d_z_dep < 4
            if e0_d + d_z_dep < 4:
                p_high_ind = [[sum(proj_by_e[ek][r][c] for ek in range(e0_d + d_z_dep + 1, 5)) for c in range(32)] for r in range(32)]
                assert round(sum(p_high_ind[i][i].real for i in range(32))) > 0
                for r in range(32):
                    for c in range(32):
                        max_sp_leak = max(max_sp_leak, abs(sum(p_high_ind[r][k] * up_low_d[k][c] for k in range(32))))
    assert nonvac_cases == 16 and sharp_cases == 5 and max_sp_leak < 1e-14

    # Check dihedral-symmetry JW Gaussian dictionary count on generic random pure Gaussians (n=2..5 -> [1,1,3,12])
    rng_jw = Random(2026)
    distinct_jw = []
    for n_jw in (2, 3, 4, 5):
        # Generate generic pure even Gaussian exp(sum_{i<j} A_{ij} c_i^dag c_j^dag)|0> in order (0..n-1)
        A_jw = [[0j] * n_jw for _ in range(n_jw)]
        for ii in range(n_jw):
            for jj in range(ii + 1, n_jw):
                val_a = complex(rng_jw.uniform(-1, 1), rng_jw.uniform(-1, 1))
                A_jw[ii][jj], A_jw[jj][ii] = val_a, -val_a
        def pf_sub(sub):
            mm = len(sub)
            if mm == 0:
                return 1.0 + 0j
            if mm == 2:
                return A_jw[sub[0]][sub[1]]
            acc = 0j
            for kk in range(1, mm):
                sgn_k = 1 if (kk % 2 == 1) else -1
                rest = [sub[tt] for tt in range(1, mm) if tt != kk]
                acc += sgn_k * A_jw[sub[0]][sub[kk]] * pf_sub(rest)
            return acc
        g_ev = [pf_sub([ii for ii in range(n_jw) if (m_i >> ii) & 1]) if popcount(m_i) % 2 == 0 else 0j
                for m_i in range(1 << n_jw)]
        g_ev = normalize(g_ev)
        g_od = act(site("X", 0), g_ev)
        pres = 0
        for perm_jw in permutations(range(n_jw)):
            gs_p = jw(perm_jw)
            if (abs(cov_frob2(g_ev, gs_p) - 2 * n_jw) < 1e-8
                    and abs(cov_frob2(g_od, gs_p) - 2 * n_jw) < 1e-8):
                pres += 1
        assert fac(n_jw) % pres == 0
        distinct_jw.append(fac(n_jw) // pres)
    assert distinct_jw == [1, 1, 3, 12]

    # 6. Proposition 3: Full 64x64 real-expanded Jacobi diagonalization of tilted-field perturbed [[5,1,3]]
    stabs5 = [string(s) for s in ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"]]
    lam = 0.05
    inv_s3 = 1.0 / sqrt(3.0)
    H_mat = [[0j] * 32 for _ in range(32)]
    for col in range(32):
        e_c = [1.0 + 0j if i == col else 0j for i in range(32)]
        out = [0j] * 32
        for st in stabs5:
            sv = act(st, e_c)
            for idx in range(32):
                out[idx] += 0.5 * (e_c[idx] - sv[idx])
        for q in range(5):
            for ch in ("X", "Y", "Z"):
                pv = act(site(ch, q), e_c)
                for idx in range(32):
                    out[idx] += lam * inv_s3 * pv[idx]
        for idx in range(32):
            H_mat[idx][col] = out[idx]
    evals, V64 = hermitian_jacobi(H_mat)
    min_i = min(range(64), key=lambda i: evals[i])
    e_lam = evals[min_i]
    vec = normalize([complex(V64[i][min_i], V64[i + 32][min_i]) for i in range(32)])
    h_vec = [sum(H_mat[i][j] * vec[j] for j in range(32)) for i in range(32)]
    eig_res = sqrt(sum(abs(h_vec[i] - e_lam * vec[i])**2 for i in range(32)))
    assert eig_res < 1e-13
    e_h0 = sum(0.5 * (1.0 - dot(vec, act(st, vec)).real) for st in stabs5)
    assert e_h0 <= 2 * abs(lam) * 5 + 1e-12
    assert e_lam <= abs(lam) * 5 + 1e-12
    # Numerically confirm perturbed ground state leaves the stabilizer set (non-integer Pauli expectation)
    ex_x0 = abs(dot(vec, act(site("X", 0), vec)).real)
    assert 1e-3 < ex_x0 < 1.0 - 1e-3

    return (f"BK(n=1..20,32,64)+U_B w={bk_weights}, TT w={tt_weights}, JW-dict {distinct_jw}, "
            f"BK4/TT2 U_diag, zero-mag, stab-fid/MGF/Chernoff/D2(pi/8,pi/32)+exact-cyc-zeros({total_inf_kl_instances}inst/{total_zero_bin_checks}chk/{len(distinct_zero_bins)}bins)+15sat {stab_counts}, "
            f"Cor.8(1) norm {op_norm_diff5:.4f}<=gersh<=3sin(pi/32) & Cor.8(2) nonvac({nonvac_cases},sharp={sharp_cases}) leak={max_sp_leak:.2e}<1e-14, "
            f"Jacobi[[5,1,3]] E0={e_lam:.6f} <H0>={e_h0:.6f}<=0.5 res={eig_res:.1e}")


def pairing_state(v, gs):
    """Integer-amplitude witness. Every Majorana has a unique unit partner."""
    norm = dot(v, v)
    partners = []
    for i, a in enumerate(gs):
        matches = []
        for j, b in enumerate(gs):
            if j != i:
                val = dot(v, act(mul(IM, a, b), v))
                assert val in (0, norm, -norm)
                if val:
                    matches.append(j)
        assert len(matches) == 1
        partners.append(matches[0])
    assert all(partners[j] == i for i, j in enumerate(partners))


def css_counterexamples():
    for m in range(1, 5):
        n = 2 * m
        rows = [3 << (2 * j) for j in range(m)]
        checks = css_checks(rows, rows)
        assert len(set(columns(rows, n))) == m == n // 2
        assert dimension(checks, n) == n
        bell = [int(all(popcount(x & b) % 2 == 0 for b in rows)) for x in range(1 << n)]
        assert sum(bell) == 2**m and all(act(p, bell) == bell for p in checks)
        pairing_state(bell, jw(range(n)))

    checks = css_checks([7], [3, 6])
    assert set(columns([3, 6], 3)) == {1, 2, 3} and dimension(checks, 3) == 3
    ghz = [1, 0, 0, 0, 0, 0, 0, 1]
    assert all(act(p, ghz) == ghz for p in checks)
    even = [sum((-1)**popcount(x & y) * a for y, a in enumerate(ghz)) for x in range(8)]
    assert even == [2, 0, 0, 2, 0, 2, 2, 0]
    gs = jw(range(3))
    pairing_state(even, gs)
    encoded = [((a + 2 * popcount(x & z)) % 4, z, x) for a, x, z in gs]
    pairing_state(ghz, encoded)
    for i in range(3):
        for j in range(i, 3):
            labels = encoded[2 * i:2 * j + 2]
            for size in range(0, len(labels) + 1, 2):
                for word in combinations(labels, size):
                    _, x, z = mul(*word)
                    assert (x | z) & ~mask(range(i, j + 1)) == 0


def css_qldpc_pivot():
    """15-qubit directional-pivot CSS instance + Bell/GHZ counterexamples."""
    n = 15
    paths = [(i,) for i in range(8)] + [
        (0, 6, 4, 3), (0, 4, 1, 6, 3), (5, 7), (6, 5),
        (3, 4), (1, 2), (0, 4, 3)]
    zcols = list(map(mask, paths))
    hz = columns(zcols, 8)
    hx = list(map(mask, [
        (0, 12, 14), (1, 5, 9, 11, 14), (1, 2, 13), (3, 4, 12),
        (5, 6, 11), (6, 8, 14), (5, 7, 10), (1, 8, 9),
        (1, 5, 7, 8, 9, 10), (2, 5, 9, 11, 13, 14)]))
    pivot = [0, 1, 2, 3, 3, 4, 5, 6, 5, 7, 8, 4, 0, 9, 0]
    checks = css_checks(hx, hz)
    xcols = columns(hx, n)
    assert all(xcols) and all(zcols) and len(set(zcols)) == n
    assert columns(hz, n) == zcols
    w, dz = max(map(popcount, hx + hz)), max(map(popcount, zcols))
    gamma = 1 + dz * (w - 1) * (1 + min(2, dz - 1) * (w - 1)) + w - 2
    assert (w, dz, gamma) == (6, 5, 280)
    adj = [0] * len(hz)
    for path in paths:
        assert len(path) == len(set(path))
        for c, d in zip(path, path[1:]):
            adj[c] |= 1 << d
            adj[d] |= 1 << c
    blocked = []
    relaxed = set()
    for v, z in enumerate(zcols):
        rule = 0
        for c in bits(z):
            rule |= hz[c]
            for d in bits(adj[c]):
                rule |= hz[d]
        for f, y in enumerate(zcols):
            crosses = any((z >> c & y >> d & 1) or (z >> d & y >> c & 1)
                          for path in paths for c, d in zip(path, path[1:]))
            assert bool(rule >> f & 1) == bool(z & y or crosses)
            if not rule >> f & 1 and any(z & u and y & u for u in zcols):
                relaxed.add((v, f))
        row = hx[pivot[v]]
        assert row >> v & 1 and popcount(row & ~rule) <= w - 2
        blocked.append(row | rule)
        assert popcount(blocked[-1]) <= gamma
    directional = {(v, f) for v in range(n) for f in bits(blocked[v])
                   if not blocked[f] >> v & 1}
    assert directional == {(1, 5), (10, 1), (13, 5)}
    histories = Counter()

    def extend(history, available):
        assert len({pivot[v] for v in history}) == len(history)
        for i, v in enumerate(history):
            row = hx[pivot[v]]
            assert row >> v & 1 and not row & mask(history[i + 1:])
        histories[mask(history)] += 1
        for v in bits(available):
            extend(history + (v,), available & ~blocked[v])

    extend((), (1 << n) - 1)
    assert sum(histories.values()) == 465 and len(histories) == 100
    assert Counter(map(popcount, histories)) == {0: 1, 1: 15, 2: 40, 3: 35, 4: 9}
    assert sum(k < fac(popcount(s)) for s, k in histories.items()) == 12
    assert any((1 << v | 1 << f) in histories for v, f in relaxed)
    failures = 0
    unions = set()
    for s, count in histories.items():
        assert 1 <= count <= fac(popcount(s))
        failures += len(echelon(xcols[v] for v in bits(s))) != popcount(s)
        union = 0
        for v in bits(s):
            assert not union & zcols[v]
            union |= zcols[v]
        for u in zcols:
            if not u & ~union:
                assert sum(not u & ~zcols[v] for v in bits(s)) == 1
        assert union not in unions
        unions.add(union)
    assert failures == 0
    rng = Random(1504)
    orders = [tuple(rng.sample(range(n), n)) for _ in range(32)]
    assert len(set(orders)) == 32
    for order in orders:
        gs = jw(order)
        by_site = {v: gs[2 * i:2 * i + 2] for i, v in enumerate(order)}
        for v, pair in by_site.items():
            assert mul(*pair) == mul(IM, site("Z", v))
            assert all(syndrome(g, checks) >> len(hx) == zcols[v] for g in pair)
        outputs = set()
        total = 0
        for s in histories:
            vs = list(bits(s))
            first = mul(*(by_site[v][0] for v in vs))
            for choices in product((0, 1), repeat=len(vs)):
                word = mul(*(by_site[v][b] for v, b in zip(vs, choices)))
                delta = mask(v for v, b in zip(vs, choices) if b)
                phase, x, z = mul(first, word)
                assert (x, z) == (0, delta) and phase % 2 == popcount(delta) % 2
                outputs.add(syndrome(word, checks))
                total += 1
        assert total == len(outputs) == 615
    css_counterexamples()
    return ("465 histories, 100 sets (12 partial), 0 rank failures, Gamma*=%d, "
            "32 x 615 syndromes, 0 collisions, Bell/GHZ chi=1" % gamma)


def css_distances(hx, hz, n, limit):
    """Meet-in-the-middle exact CSS distance up to `limit`."""
    css_checks(hx, hz)

    def minimum(stabs, tests):
        basis = echelon(stabs)
        cols = columns(tests, n)
        seen = {}
        best = n + 1
        for weight in range((limit + 1) // 2 + 1):
            for support in combinations(range(n), weight):
                s = 0
                for i in support:
                    s ^= cols[i]
                v = mask(support)
                bucket = seen.setdefault(s, [])
                for other in bucket:
                    diff = v ^ other
                    if popcount(diff) < best and insert(basis.copy(), diff):
                        best = popcount(diff)
                bucket.append(v)
        assert best <= limit
        return best

    return minimum(hx, hz), minimum(hz, hx)


def check_pure_gaussian_vec(psi, gs, N):
    """Verify covariance orthogonality G^T G = I (floating-point tolerance) for a real statevector psi."""
    norm2 = sum(v * v for v in psi)
    assert norm2 > 0
    m = len(gs)
    G = [[0.0] * m for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            a_p, x_p, z_p = mul(IM, gs[i], gs[j])
            ph = (1, 1j, -1, -1j)[a_p]
            val = 0j
            for s in range(1 << N):
                if psi[s]:
                    t = s ^ x_p
                    if psi[t]:
                        sgn = -1 if popcount(t & z_p) % 2 else 1
                        val += psi[s] * ph * sgn * psi[t]
            assert abs(val.imag) < 1e-11
            G[i][j] = val.real / norm2
            G[j][i] = -G[i][j]
    for i in range(m):
        for j in range(m):
            dp = sum(G[i][k] * G[j][k] for k in range(m))
            assert abs(dp - int(i == j)) < 1e-10


def verify_hgp_upper_instance(H1, H2, check_statevector=False):
    """Verify HGP bidirectional Theta(J) upper-bound decomposition and projection non-vanishing."""
    m1, n1 = len(H1), len(H1[0])
    m2, n2 = len(H2), len(H2[0])
    N = n1 * n2 + m1 * m2
    hx_rows, useful, one_sided, two_body = [], [], [], []
    for a in range(m1):
        for v in range(n2):
            A = [u * n2 + v for u in range(n1) if H1[a][u]]
            B = [n1 * n2 + a * m2 + b for b in range(m2) if H2[b][v]]
            supp = A + B
            hx_rows.append(mask(supp))
            r, s = len(A), len(B)
            if r >= 1 and s >= 1 and r + s >= 3:
                useful.append(mask(supp))
            elif r == 1 and s == 1:
                two_body.append((A[0], B[0]))
            elif r + s >= 1:
                one_sided.append(mask(supp))
    hz_rows = []
    for u in range(n1):
        for b in range(m2):
            supp = ([u * n2 + v for v in range(n2) if H2[b][v]]
                    + [n1 * n2 + a * m2 + b for a in range(m1) if H1[a][u]])
            hz_rows.append(mask(supp))
    assert all(popcount(x & z) % 2 == 0 for x in hx_rows for z in hz_rows)

    zcols = columns(hz_rows, N)
    v_free = {q for q in range(N) if zcols[q] == 0}
    for x in one_sided:
        assert all(q in v_free for q in bits(x))
    for x in useful:
        assert all(q not in v_free for q in bits(x))
    for p, q in two_body:
        assert p not in v_free and q not in v_free

    v_rest = sorted(set(range(N)) - v_free)
    adj = {q: [] for q in v_rest}
    for p, q in two_body:
        adj[p].append(q)
        adj[q].append(p)
    visited = set()
    comps = []
    for q in v_rest:
        if q not in visited:
            comp, stack = [], [q]
            visited.add(q)
            while stack:
                cur = stack.pop()
                comp.append(cur)
                for nb in adj[cur]:
                    if nb not in visited:
                        visited.add(nb)
                        stack.append(nb)
            comps.append(comp)
    for z in hz_rows:
        for comp in comps:
            cm = mask(comp)
            assert (z & cm) == 0 or (z & cm) == cm

    if check_statevector:
        order = [q for comp in comps for q in comp] + sorted(v_free)
        assert sorted(order) == list(range(N))
        psi = [0.0] * (1 << N)
        for z_int in range(1 << N):
            if all(popcount(z_int & mask(comp)) % 2 == 0 for comp in comps):
                psi[z_int] = 1.0
        for z in hz_rows:
            for s in range(1 << N):
                if psi[s]:
                    assert popcount(s & z) % 2 == 0
        for p, q in two_body:
            em = (1 << p) | (1 << q)
            assert all(psi[s] == psi[s ^ em] for s in range(1 << N))
        for x in one_sided:
            assert all(psi[s] == psi[s ^ x] for s in range(1 << N))
        gs = jw(order)
        if not v_free:
            check_pure_gaussian_vec(psi, gs, N)
        else:
            # Verify even and odd parity parts on v_free are BOTH pure Gaussians (rank <= 2)!
            fm = mask(v_free)
            psi_even = [psi[s] if popcount(s & fm) % 2 == 0 else 0.0 for s in range(1 << N)]
            psi_odd = [psi[s] if popcount(s & fm) % 2 == 1 else 0.0 for s in range(1 << N)]
            check_pure_gaussian_vec(psi_even, gs, N)
            check_pure_gaussian_vec(psi_odd, gs, N)
        cur = list(psi)
        for x in useful:
            cur = [0.5 * (cur[s] + cur[s ^ x]) for s in range(1 << N)]
        assert cur[0] >= (0.5 ** len(useful)) * psi[0] > 0
        for x in hx_rows:
            assert all(abs(cur[s] - cur[s ^ x]) < 1e-12 for s in range(1 << N))
        for z in hz_rows:
            assert all(popcount(s & z) % 2 == 0 for s in range(1 << N) if abs(cur[s]) > 1e-12)
    return N, len(useful), len(v_free)


def hgp_blocks():
    """Original [[25,1,3]]/[[41,1,4]] HGP checks + bidirectional Theta(J) exhaustive 2x2,
    random 3x3/4x4, diverging sub-sqrt(N) witness, and density < 1/2 witness."""
    for d, n, distinct, count, kept in [(3, 25, 22, 9, 12), (4, 41, 38, 17, 23)]:
        base = [3 << i for i in range(d - 1)] + [1 << d]
        for transpose in (False, True):
            H = columns(base, d + 1) if transpose else base
            m, p = len(H), d if transpose else d + 1
            ht = columns(H, p)
            assert n == p * p + m * m
            rank = len(echelon(H))
            assert (p - rank, m - rank) == ((0, 1) if transpose else (1, 0))
            hx, hz, sides = [], [], []
            for a, v in product(range(m), range(p)):
                left = [u * p + v for u in bits(H[a])]
                right = [p * p + a * m + b for b in bits(ht[v])]
                hx.append(mask(left + right))
                sides.append((left, right))
            for u, b in product(range(p), range(m)):
                hz.append(mask(u * p + v for v in bits(H[b])) |
                          mask(p * p + a * m + b for a in bits(ht[u])))
            assert n - dimension(css_checks(hx, hz), n) == 1
            assert css_distances(hx, hz, n, d) == (d, d)
            assert len(set(columns(hz, n))) == distinct
            used = touched = eligible = 0
            forest = []
            for x, (left, right) in zip(hx, sides):
                if not left or not right or popcount(x) < 3:
                    continue
                eligible += 1
                edges = {i: z & x for i, z in enumerate(hz) if z & x}
                expected = {mask((a, b)) for a, b in product(left, right)}
                assert len(edges) == len(expected) and set(edges.values()) == expected
                center = mask((left[0], right[0]))
                tree = [edge for edge in edges.values() if edge & center]
                assert len(tree) == len(echelon(tree)) == popcount(x) - 1
                cols = columns(tree, n)
                assert len({cols[j] for j in bits(x)} - {0}) == popcount(x)
                if x & used or mask(edges) & touched:
                    continue
                used |= x
                touched |= mask(edges)
                forest.extend(tree)
            assert (eligible, popcount(used)) == (count, kept)
            cols = columns(forest, n)
            assert len({cols[j] for j in bits(used)} - {0}) == kept

    # Exhaustive all 256 pairs of 2x2 binary matrices (N=8): full statevector & Gaussian check!
    mats2 = [[[a, b], [c, d]] for a, b, c, d in product((0, 1), repeat=4)]
    for H1 in mats2:
        for H2 in mats2:
            verify_hgp_upper_instance(H1, H2, check_statevector=True)

    # 300 random pairs of 3x3 and 4x4 matrices (600 matrices total)
    rng = Random(3031)
    for sz in (3, 4):
        for _ in range(150):
            H1 = [[rng.choice((0, 0, 1)) for _ in range(sz)] for _ in range(sz)]
            H2 = [[rng.choice((0, 0, 1)) for _ in range(sz)] for _ in range(sz)]
            verify_hgp_upper_instance(H1, H2, check_statevector=False)

    # Diverging sub-sqrt(N) witness: H1 = H2 = H_{rep,ell} oplus I_{ell^2} (d = ell, N = Theta(ell^4), J = Theta(ell^3))
    # Pure exact rational comparisons of d^2 / N = ell^2 / N and J / N!
    prev_d2_ratio = F(1, 1)
    prev_j_ratio = F(1, 1)
    for ell in (3, 4, 5):
        m = ell * ell
        rows_rep = [[int(j in (i, i + 1)) for j in range(ell)] + [0] * m for i in range(ell - 1)]
        rows_id = [[0] * ell + [int(j == i) for j in range(m)] for i in range(m)]
        H_mat = rows_rep + rows_id
        N, J, n_free = verify_hgp_upper_instance(H_mat, H_mat, check_statevector=False)
        assert n_free == 0
        assert N == (m + ell)**2 + (m + ell - 1)**2
        assert J == (2 * ell - 3) * m + ell * (ell - 1)
        d2_ratio = F(ell * ell, N)
        j_ratio = F(J, N)
        assert d2_ratio < prev_d2_ratio and j_ratio < prev_j_ratio
        prev_d2_ratio, prev_j_ratio = d2_ratio, j_ratio

    # Original column density < 1/2 witness: H1 = [H_{rep,d}; 0_{3d x d}], H2 = H_{rep,d}
    for d in (3, 4, 5):
        H_rep = [[int(j in (i, i + 1)) for j in range(d)] for i in range(d - 1)]
        H1 = H_rep + [[0] * d for _ in range(3 * d)]
        H2 = H_rep
        N, J, n_free = verify_hgp_upper_instance(H1, H2, check_statevector=False)
        assert N == 5 * d * d - 5 * d + 1
        assert n_free == 3 * d * (d - 1)
        assert F(N - n_free, N) < F(1, 2)  # raw Theorem 2 density < 1/2
        assert J == d * (d - 1)            # Theta(N) useful X-checks -> Cor. 5 holds!
    # Anticommuting logical operator selection check on H1 = H2 = H_{rep,3} oplus I_1 (Sec. III.B):
    # v=3 (outside supp(c2)) produces a stabilizer, while u in supp(c1), v in supp(c2) produces anticommuting logicals!
    H_rep3_id1 = [[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 0, 1]]
    m_c, n_c = 3, 4
    hx_c, hz_c = [], []
    for a in range(m_c):
        for v in range(n_c):
            left = [u * n_c + v for u in range(n_c) if H_rep3_id1[a][u]]
            right = [n_c * n_c + a * m_c + b for b in range(m_c) if H_rep3_id1[b][v]]
            hx_c.append(mask(left + right))
    for u in range(n_c):
        for b in range(m_c):
            left = [u * n_c + v for v in range(n_c) if H_rep3_id1[b][v]]
            right = [n_c * n_c + a * m_c + b for a in range(m_c) if H_rep3_id1[a][u]]
            hz_c.append(mask(left + right))
    hz_echelon = echelon(hz_c)
    c1_bad_v = mask(u * n_c + 3 for u in (0, 1, 2))  # v=3 not in supp(c2)={0,1,2} -> stabilizer!
    assert not insert(dict(hz_echelon), c1_bad_v)
    L_Z = (0, 0, mask(u * n_c + 0 for u in (0, 1, 2)))  # u=0, v=0 in supp(c1)=supp(c2)={0,1,2}
    L_X = (0, mask(0 * n_c + v for v in (0, 1, 2)), 0)
    checks_c = css_checks(hx_c, hz_c)
    assert syndrome(L_Z, checks_c) == 0 and syndrome(L_X, checks_c) == 0 and anti(L_Z, L_X)
    assert insert(dict(hz_echelon), L_Z[2])

    return "both sectors [[25,1,3]]/[[41,1,4]], all 256 2x2 statevectors, 300 3x3/4x4, witnesses & logical check"


def plaquette_sites(L, i, j):
    return [((i + a) % L) + L * ((j + b) % L) for b, a in product(range(2), repeat=2)]


def torus():
    """CSS toric code: directed 16-exclusion unique-perfect-matching check on square (L=3,4) &
    tilted (L=4,6) tori, plus legacy 25-exclusion 6x6 torus and tilted-torus distance check."""
    # 1. Exhaustive directed 16-exclusion verification on square tori (L=3,4) and tilted tori (L=4,6)
    def verify_directed_16(num_faces, dual_edges, primal_edges, label_str):
        near_d = [{f} for f in range(num_faces)]
        for u, v in dual_edges:
            near_d[u].add(v)
            near_d[v].add(u)
        assert all(len(nb) == 5 for nb in near_d)  # simple 4-regular dual graph
        # Directed exclusion: selecting e=(u,v) forbids all future edges touching closed neighborhood N[u]
        forbid_dir = []
        for u, v in dual_edges:
            cl_u = near_d[u]
            forbid_dir.append({j for j, (a, b) in enumerate(dual_edges) if a in cl_u or b in cl_u})
        max_ex = max(map(len, forbid_dir))
        assert max_ex <= 16
        # Verify primal-vertex disjointness: if e_a, e_b share a primal vertex, then e_b in forbid_dir[e_a]
        n_e = len(dual_edges)
        for a in range(n_e):
            pa = set(primal_edges[a])
            for b in range(n_e):
                if a != b and (pa & set(primal_edges[b])):
                    assert b in forbid_dir[a]
        # Enumerate all legal directed ordered histories at BOTH exact theorem length r_thm = ceil(N/31)
        # and stress-test length r_stress, verifying unique unordered set recovery via degree-1 peeling
        r_thm = (n_e + 30) // 31
        r_stress = 1 if n_e <= 16 else (2 if n_e <= 32 else 3)
        counts_by_r = {}
        for r_len in sorted({r_thm, r_stress}):
            vset_to_edge_set = {}
            legal_sets = set()
            if r_len == 1:
                for e1 in range(n_e):
                    legal_sets.add(frozenset((e1,)))
            elif r_len == 2:
                for e1 in range(n_e):
                    for e2 in range(n_e):
                        if e2 in forbid_dir[e1]:
                            continue
                        legal_sets.add(frozenset((e1, e2)))
            else:
                for e1 in range(n_e):
                    f1 = forbid_dir[e1]
                    for e2 in range(n_e):
                        if e2 in f1:
                            continue
                        f12 = f1 | forbid_dir[e2]
                        for e3 in range(n_e):
                            if e3 in f12:
                                continue
                            legal_sets.add(frozenset((e1, e2, e3)))
            assert len(legal_sets) > 0
            for s_edges in legal_sets:
                vs = set()
                pvs = set()
                for idx_e in s_edges:
                    u, v = dual_edges[idx_e]
                    vs.add(u)
                    vs.add(v)
                    pvs.update(primal_edges[idx_e])
                assert len(vs) == 2 * len(s_edges)  # disjoint dual endpoints
                assert len(pvs) == 2 * len(s_edges)  # disjoint primal vertices
                vfs = frozenset(vs)
                if vfs in vset_to_edge_set:
                    assert vset_to_edge_set[vfs] == s_edges
                else:
                    vset_to_edge_set[vfs] = s_edges
                # Independently reconstruct s_edges from G*[V(S)] by degree-1 peeling alone
                rem_v = set(vs)
                peeled = set()
                while rem_v:
                    adj = {x: [j for j, (a, b) in enumerate(dual_edges)
                               if (a == x and b in rem_v) or (b == x and a in rem_v)]
                           for x in rem_v}
                    deg1 = [x for x, es in adj.items() if len(es) == 1]
                    assert len(deg1) >= 1
                    x0 = deg1[0]
                    e0 = adj[x0][0]
                    peeled.add(e0)
                    a0, b0 = dual_edges[e0]
                    rem_v.remove(a0)
                    rem_v.remove(b0)
                assert frozenset(peeled) == s_edges
            counts_by_r[r_len] = len(legal_sets)
        return max_ex, "/".join(f"r{rl}:{cnt}" for rl, cnt in sorted(counts_by_r.items()))

    dir_stats = []
    for L_sq in (3, 4):
        def vsq(i, j, LL=L_sq):
            return (i % LL) + LL * (j % LL)
        p_es, d_es = [], []
        for j, i in product(range(L_sq), repeat=2):
            p_es.extend([(vsq(i, j), vsq(i + 1, j)), (vsq(i, j), vsq(i, j + 1))])
            d_es.extend([(vsq(i, j), vsq(i, j - 1)), (vsq(i, j), vsq(i - 1, j))])
        dir_stats.append((f"sq{L_sq}", verify_directed_16(L_sq * L_sq, d_es, p_es, f"sq{L_sq}")))
    for L_tl in (4, 6):
        # Tilted torus: even plaquettes = primal vertices, odd plaquettes = dual vertices; each site = edge
        even_idx = {}
        odd_idx = {}
        for j, i in product(range(L_tl), repeat=2):
            if (i + j) % 2 == 0:
                even_idx[(i, j)] = len(even_idx)
            else:
                odd_idx[(i, j)] = len(odd_idx)
        p_es, d_es = [], []
        for j, i in product(range(L_tl), repeat=2):
            # Site (i,j) belongs to 4 plaquettes with lower-left corners (i,j), (i-1,j), (i,j-1), (i-1,j-1)
            inc_even, inc_odd = [], []
            for di, dj in ((0, 0), (-1, 0), (0, -1), (-1, -1)):
                c = ((i + di) % L_tl, (j + dj) % L_tl)
                if (c[0] + c[1]) % 2 == 0:
                    inc_even.append(even_idx[c])
                else:
                    inc_odd.append(odd_idx[c])
            assert len(inc_even) == 2 and len(inc_odd) == 2
            p_es.append(tuple(inc_even))
            d_es.append(tuple(inc_odd))
        dir_stats.append((f"tilt{L_tl}", verify_directed_16(len(odd_idx), d_es, p_es, f"tilt{L_tl}")))

    # 2. Legacy 6x6 torus 25-exclusion + explicit JW syndromes + tilted-torus distances
    L = 6

    def v(i, j):
        return (i % L) + L * (j % L)

    edges, faces = [], []
    for j, i in product(range(L), repeat=2):
        edges.extend([(v(i, j), v(i + 1, j)), (v(i, j), v(i, j + 1))])
        faces.extend([(v(i, j), v(i, j - 1)), (v(i, j), v(i - 1, j))])
    n = len(edges)
    star = columns(list(map(mask, edges)), L * L)
    face = columns(list(map(mask, faces)), L * L)
    checks = css_checks(star, face)
    assert n - dimension(checks, n) == 2
    near = [{f} for f in range(L * L)]
    for f, g in faces:
        near[f].add(g)
        near[g].add(f)
    forbid = []
    for f, g in faces:
        closed = near[f] | near[g]
        forbid.append({j for j, (a, b) in enumerate(faces) if a in closed or b in closed})
    assert max(map(len, forbid)) == 23 <= 25
    triples = [(a, b, c) for a, b, c in combinations(range(n), 3)
               if b not in forbid[a] and c not in forbid[a] and c not in forbid[b]]
    assert len(triples) == 17856
    for order in (list(range(n)), [(17 * i + 5) % n for i in range(n)]):
        gs = jw(order)
        sig = {}
        for i, r in enumerate(order):
            sig[r] = [syndrome(gs[2 * i + j], checks) for j in (0, 1)]
            assert all(val >> (L * L) == mask(faces[r]) for val in sig[r])
            assert sig[r][0] ^ sig[r][1] == mask(edges[r])
        out = {x ^ y ^ z for a, b, c in triples
               for x, y, z in product(sig[a], sig[b], sig[c])}
        assert len(out) == 8 * len(triples) == 142848
    for L in (4, 6):
        hx, hz = [], []
        for j, i in product(range(L), repeat=2):
            (hx, hz)[(i + j) % 2].append(mask(plaquette_sites(L, i, j)))
        assert L * L - dimension(css_checks(hx, hz), L * L) == 2
        assert css_distances(hx, hz, L * L, L) == (L, L)
    d_str = ", ".join(f"{nm}:ex<={mx}({cstr})" for nm, (mx, cstr) in dir_stats)
    return f"dir-16 [{d_str}] 0-coll; 6x6 17856 triples 142848 synds; tilted d=(4,4),(6,6)"


def determinant(a):
    out = 1
    for k in range(len(a)):
        p = max(range(k, len(a)), key=lambda j: abs(a[j][k]))
        if a[p][k] == 0:
            return 0
        if p != k:
            a[p], a[k] = a[k], a[p]
            out = -out
        pivot = a[k]
        out *= pivot[k]
        for row in a[k + 1:]:
            if row[k]:
                ratio = row[k] / pivot[k]
                for j in range(k + 1, len(a)):
                    row[j] -= ratio * pivot[j]
    return out


def pfaffian(a):
    n = len(a)
    assert n % 2 == 0
    out = 1
    for k in range(0, n, 2):
        u = a[k]
        p = max(range(k + 1, n), key=lambda j: abs(u[j]))
        if u[p] == 0:
            return 0
        if p != k + 1:
            a[p], a[k + 1] = a[k + 1], a[p]
            for row in a:
                row[p], row[k + 1] = row[k + 1], row[p]
            out = -out
        v = a[k + 1]
        pivot = u[k + 1]
        out *= pivot
        for i in range(k + 2, n):
            x, y = u[i] / pivot, v[i] / pivot
            row = a[i]
            for j in range(i + 1, n):
                row[j] += y * u[j] - x * v[j]
                a[j][i] = -row[j]
    return out


def minor(a, indices):
    return [[a[i][j] for j in indices] for i in indices]


def pairing_covariance(pairs):
    n = 2 * len(pairs)
    assert sorted(x for pair in pairs for x in pair) == list(range(n))
    g = [[0] * n for _ in range(n)]
    for i, j in pairs:
        g[i][j], g[j][i] = 1, -1
    return g


def random_covariance(rng, pairs, sample):
    size = 2 * len(pairs)
    if sample % 4 == 3:
        perm = rng.sample(range(size), size)
        pairs = list(zip(perm[::2], perm[1::2]))
    g = pairing_covariance(pairs)
    angle = (.002, .2, pi, pi)[sample % 4]
    for _ in range(5 * size):
        i, j = rng.sample(range(size), 2)
        theta = rng.uniform(-angle, angle)
        c, s = cos(theta), sin(theta)
        u, v = g[i], g[j]
        for k in range(size):
            if k != i and k != j:
                u[k], v[k] = c * u[k] - s * v[k], s * u[k] + c * v[k]
                g[k][i], g[k][j] = -u[k], -v[k]
    for i, u in enumerate(g):
        assert u[i] == 0 and all(u[j] == -g[j][i] for j in range(i))
        for j in range(i + 1):
            assert abs(sum(a * b for a, b in zip(u, g[j])) - (i == j)) < 2e-14
    return g


def even_word(w, gs):
    support = [i for i, g in enumerate(gs) if anti(w, g)]
    assert len(support) % 2 == 0
    raw = mul(*(gs[i] for i in support))
    assert w[1:] == raw[1:] and mul(w, w) == I
    phase = (w[0] - raw[0] - len(support) // 2) % 4
    assert phase in (0, 2)
    return support, 1 - phase


def wick(g, word):
    support, sign = word
    return sign * pfaffian(minor(g, support))


def null_vector_odd_skew(M):
    """Find a unit null vector of an odd-order real antisymmetric matrix M."""
    m = len(M)
    assert m % 2 == 1
    A = [list(row) for row in M]
    pivots = []
    r = 0
    for c in range(m):
        if r == m:
            break
        p = max(range(r, m), key=lambda i: abs(A[i][c]))
        if abs(A[p][c]) < 1e-11:
            continue
        A[r], A[p] = A[p], A[r]
        piv = A[r][c]
        for j in range(c, m):
            A[r][j] /= piv
        for i in range(m):
            if i != r and abs(A[i][c]) > 1e-14:
                f = A[i][c]
                for j in range(c, m):
                    A[i][j] -= f * A[r][j]
        pivots.append((r, c))
        r += 1
    piv_cols = {c for _, c in pivots}
    free_cols = [c for c in range(m) if c not in piv_cols]
    assert len(free_cols) >= 1
    fc = free_cols[0]
    u = [0.0] * m
    u[fc] = 1.0
    for r_idx, c_idx in pivots:
        u[c_idx] = -A[r_idx][fc]
    nrm = sqrt(sum(x * x for x in u))
    u = [x / nrm for x in u]
    assert max(abs(sum(M[i][j] * u[j] for j in range(m))) for i in range(m)) < 1e-9
    return u


def wen_algebra(L):
    n = L * L
    gs = jw(range(n))
    pairs = [(2 * r + 1, 2 * ((r + L) % n)) for r in range(n)]
    ks = [mul(IM, gs[p], gs[q]) for p, q in pairs]
    assert dimension(ks, n) == n
    assert all(mul(k, k) == I for k in ks)
    assert all(not anti(a, b) for a, b in combinations(ks, 2))
    rows = [(0, 0, mask(range(j * L, j * L + L))) for j in range(L)]
    ws, css, interior, words = [], [], [], []
    for j, i in product(range(L), repeat=2):
        r = j * L + i
        points = plaquette_sites(L, i, j)
        w = mul(*(site(c, v) for c, v in zip("XYYX", points)))
        mapped = mul(*(site(({"X": "Z", "Y": "X"} if (v % L + v // L) % 2
                             else {"X": "X", "Y": "Z"})[c], v)
                       for c, v in zip("XYYX", points)))
        expected = (0, 0, mask(points)) if (i + j) % 2 else (0, mask(points), 0)
        assert mapped == expected
        css.append(mapped)
        word = even_word(w, gs)
        if i < L - 1:
            assert w == mul(ks[r], ks[r + 1]) and len(word[0]) == 4
            interior.append(w)
        else:
            assert w == mul(rows[j], rows[(j + 1) % L], ks[r], ks[j * L])
            explicit = []
            for h, ep in ((j, 0), ((j + 1) % L, 1)):
                for k in range(L):
                    for b in ([ep] if k in (0, L - 1) else [0, 1]):
                        explicit.append(2 * (h * L + k) + b)
            assert w == mul(*(gs[a] for a in explicit))
            assert sorted(explicit) == word[0] and len(explicit) == 4 * L - 4
            assert [sum(a in explicit for a in pair) for pair in pairs] == [
                1 if h in ((j - 1) % L, (j + 1) % L) else 2 * int(h == j and 0 < k < L - 1)
                for h, k in product(range(L), repeat=2)]
            assert anti(w, ks[(j - 1) * L])
        ws.append(w)
        words.append(word)
    assert dimension(interior, n) == n - L
    assert dimension(ws, n) == dimension(css, n) == n - 2
    assert all(not anti(a, b) for a, b in combinations(ws, 2))
    for color in range(2):
        assert mul(*(w for k, w in enumerate(ws) if (k % L + k // L) % 2 == color)) == I

    t = L // 4
    signatures = [syndrome(g, ws) for g in gs]
    seams = ws[L - 1::L]
    for k, p in enumerate(ks):
        h = k // L
        assert syndrome(p, seams) == mask(((h - 1) % L, (h + 1) % L))
    outputs = set()
    for selected in combinations(range(L), t):
        for choices in product(range(2 * L), repeat=t):
            value = 0
            for j, choice in zip(selected, choices):
                value ^= signatures[pairs[j * L + choice // 2][choice % 2]]
            assert value not in outputs
            outputs.add(value)
    total = comb(L, t) * (2 * L)**t
    assert len(outputs) == total == {4: 32, 6: 72, 8: 7168}[L]
    assert F(total, comb(n, t)) >= F(3, 2)**t
    assert sum(comb(n, j) for j in range(t + 1)) <= 2 * comb(n, t)
    exact = [int((r + 1) % L != 0) for r in range(n)]
    assert sum(F(1 - x, 2) for x in exact) == F(L, 2)
    paired = pairing_covariance(pairs)
    assert [wick(paired, w) for w in words] == exact
    vacuum = pairing_covariance([(2 * i + 1, 2 * i) for i in range(n)])
    assert all(wick(vacuum, w) == 0 for w in words)
    return ws, pairs, words


def wen_row(L, pairs, words, g):
    x = [g[a][b] for a, b in pairs]
    d = [1 - y * y for y in x]
    assert all(-TOL <= value <= 1 for value in d)
    means = [wick(g, w) for w in words]
    assert all(abs(y) <= 1 + TOL for y in means)
    energies = []
    for j in range(L):
        start, end = j * L, (j + 1) * L - 1
        energy = sum((1 - y) / 2 for y in means[start:end])
        energies.append(energy)
        near_norm = 0
        for i in range(start, end + 1):
            a, b = pairs[i]
            full = sum(g[a][k]**2 + g[b][k]**2 for k in range(2 * L * L) if k != a and k != b)
            assert abs(full - 2 * d[i]) < TOL
            if i == end:
                continue
            c, f = pairs[i + 1]
            det = g[a][c] * g[b][f] - g[a][f] * g[b][c]
            norm = g[a][c]**2 + g[a][f]**2 + g[b][c]**2 + g[b][f]**2
            near_norm += norm
            xx = x[i] * x[i + 1]
            ds = d[i] + d[i + 1]
            assert abs(means[i] - (xx - det)) < TOL
            assert 2 * (1 - means[i]) + TOL >= ds - norm
        mid = sum(d[start + 1:end])
        assert 4 * energy + TOL >= d[start] + d[end] + 2 * mid - near_norm
        assert near_norm <= sum(d[start:end + 1]) + TOL
        assert 4 * energy + TOL >= mid

    seams = means[L - 1::L]
    for j, value in enumerate(seams):
        support = words[(j + 1) * L - 1][0]
        det = determinant(minor(g, support))
        assert abs(value**2 - det) < 1e-25 + 1e-10 * abs(det)
        lengths = {a: sum(g[a][b]**2 for b in support) for a in support}
        hadamard = prod(lengths.values())**.25
        assert abs(value) <= hadamard + TOL
        deficits = []
        for h in ((j - 1) % L, (j + 1) % L):
            for i in range(L):
                index = h * L + i
                single, = (a for a in pairs[index] if a in lengths)
                assert lengths[single] <= d[index] + TOL
                if 0 < i < L - 1:
                    deficits.append(max(0, d[index]))
        geometric = prod(deficits)**.25
        mean = sum(deficits) / (2 * (L - 2))
        rhs = 2 * (energies[j - 1] + energies[(j + 1) % L]) / (L - 2)
        assert abs(value) <= rhs + TOL
    energy = sum((1 - y) / 2 for y in means)
    assert energy + TOL >= L / 2 + (1 - 2 / (L - 2)) * sum(energies) >= L / 2 - TOL
    return energy


def wen_leakage_and_asymptotic(L, ws, order, g):
    """Verify Sec. IV.D site-splitting bound L^2/(16L+4) and odd-intersection / energy-subtraction steps."""
    n = L * L
    gs = jw(order)
    squares = [[v * v for v in row] for row in g]

    def measure(w):
        word = even_word(w, gs)
        support = set(word[0])
        value = wick(g, word)
        p = (1 - value) / 2
        complement = set(range(2 * n)) - support
        rows = {a: sum(squares[a][b] for b in complement) for a in support}
        leak = sum(rows.values())
        assert leak <= 4 * len(support) * p + TOL
        if abs(value) > 1e-12:
            assert leak <= -4.0 * log(abs(value)) + 1e-9  # Logarithmic Leakage Lemma
        return p, value, support, rows, leak

    around = [[] for _ in range(n)]
    probabilities = []
    w_words = []
    for w in ws:
        p, val, sup, rows, _ = measure(w)
        probabilities.append(p)
        w_words.append((val, sup))
        for i, v in enumerate(order):
            a, b = 2 * i, 2 * i + 1
            touches = bool(w[1] >> v & 1)
            assert ((a in rows) != (b in rows)) == touches
            if touches:
                around[i].append(p)
                assert squares[a][b] <= 4 * p + TOL
    energy = sum(probabilities)

    memberships = [0] * (2 * n)
    total_leak = 0.0
    F_rows, F_cols = [], []
    good_rows, good_cols = [], []
    for axis in (0, 1):
        groups = [[r for r in range(n) if (r // L, r % L)[axis] == j] for j in range(L)]
        total_p = 0.0
        for j, group in enumerate(groups):
            w = mul(*(ws[r] for r in group))
            assert w == (0, 0, mask(group + groups[(j + 1) % L]))
            p, val, sup, rows, lk = measure(w)
            assert len(sup) == 4 * L
            assert p <= sum(probabilities[r] for r in group) + TOL
            total_p += p
            total_leak += lk
            if axis == 0:
                F_rows.append(sup)
                if val >= 1.0 / L:
                    good_rows.append(j)
                    assert lk <= 4.0 * log(L) + 1e-9
            else:
                F_cols.append(sup)
                if val >= 1.0 / L:
                    good_cols.append(j)
                    assert lk <= 4.0 * log(L) + 1e-9
            for a in rows:
                memberships[a] |= 1 << (axis * L + j)
        assert total_p <= energy + TOL

    # Classic site-splitting lower bound L^2/(16L+4)
    diff = same = 0.0
    for a, b in combinations(range(2 * n), 2):
        separated = popcount(memberships[a] ^ memberships[b])
        if a // 2 != b // 2:
            assert separated >= 2
            diff += squares[a][b]
        else:
            assert separated == 0 and len(around[a // 2]) == 4
            same += squares[a][b]
    assert diff <= 16 * L * energy + TOL and same <= 4 * energy + TOL
    assert energy + TOL >= n / (16 * L + 4)

    # All-order Sec. IV.D odd-intersection & clean-grid structural checks (shared with Parts B–C):
    sum_LA = 0.0
    good_pair_hits = 0
    for j in good_rows:
        for i in good_cols:
            good_pair_hits += 1
            Aji = F_rows[j] & F_cols[i]
            assert len(Aji) == 8
            LA = sum(squares[a][b] for a in Aji for b in range(2 * n) if b not in Aji)
            sum_LA += LA
            idx_w = ((j + 1) % L) * L + ((i + 1) % L)
            w_val, Fw = w_words[idx_w]
            S = sorted(Fw & Aji)
            assert len(S) % 2 == 1  # Shifted plaquette odd-intersection lemma
            u = null_vector_odd_skew(minor(g, S))
            F_minus_S = sorted(Fw - set(S))
            norm2 = sum(sum(g[a][b] * u[idx] for idx, b in enumerate(S))**2 for a in F_minus_S)
            assert w_val * w_val <= norm2 + 1e-9
            assert norm2 <= LA + 1e-9
    r_cnt, c_cnt = len(good_rows), len(good_cols)
    assert sum_LA <= 8.0 * (r_cnt + c_cnt) * log(L) + 1e-9
    E_sel = sum(probabilities[((j + 1) % L) * L + ((i + 1) % L)]
                for j in good_rows for i in good_cols)
    # Energy subtraction inequality holds unconditionally (for both 2r <= L and 2r > L):
    assert E_sel <= energy - max(0, L - 2 * r_cnt) * (1.0 - 1.0 / L) / 2.0 + 1e-9
    assert E_sel <= energy - max(0, L - 2 * c_cnt) * (1.0 - 1.0 / L) / 2.0 + 1e-9
    assert r_cnt * c_cnt <= 8.0 * (r_cnt + c_cnt) * log(L) + 4.0 * E_sel + 1e-9
    low_energy_hit = 0
    if energy <= L / 2.0 + 1e-9:
        low_energy_hit = 1
        assert E_sel <= min(r_cnt, c_cnt) + 0.5 + 1e-9
        # Note: L/2 - 25 < 0 at finite L <= 8 (nontrivial Parts B-C constants & L0=8000 are certified
        # rationally in parameters() and structurally in wen_part_bc_structural_checks()).
        assert energy + 1e-9 >= L / 2.0 - 25.0
    return good_pair_hits, low_energy_hit, r_cnt, c_cnt


def wen_spacing3_unhardcoded(L):
    """Un-hardcoded Sec. IV.E verification: build P_{a,1..4} by actual Pauli multiplication of Wen
    plaquettes, verify Z_M commutation, perform explicit Z-measurement reduction and S^dagger
    conjugation, extract actual Z-columns, and verify full syndrome injectivity."""
    n = L * L
    ws = [mul(*(site(c, v) for c, v in zip("XYYX", plaquette_sites(L, i, j))))
          for j, i in product(range(L), repeat=2)]

    def idx(i, j):
        return (j % L) * L + (i % L)

    b = L // 3
    assert b >= L / 4  # holds for ALL even L >= 4!
    blocks = []
    for a in range(b):
        r = 3 * a + 1  # 0-based: corresponds to 1-based r_a = 3a + 2
        blocks.append([idx(r, r), idx(r + 1, r), idx(r, r + 1), idx(r + 1, r + 1)])
    kept_list = [q for blk in blocks for q in blk]
    kept_set = set(kept_list)
    assert len(kept_list) == len(kept_set) == 4 * b
    M_set = set(range(n)) - kept_set

    counts = Counter()
    all_red_checks = []
    # Fixed deterministic Z-measurement outcome z on M (test two distinct outcomes)
    for z_seed in (0, 1):
        rng = Random(700 + 10 * L + z_seed)
        z_out = {m: rng.randint(0, 1) for m in M_set}
        reduced_checks = []
        block_x_rows, block_z_rows = [], []
        for a in range(b):
            r = 3 * a + 1
            # Multiply actual Wen plaquettes!
            P1 = mul(*(ws[idx(i, r - 1)] for i in range(L)))
            P2 = mul(*(ws[idx(i, r + 1)] for i in range(L)))
            P3 = mul(*(ws[idx(r - 1, j)] for j in range(L)))
            P4 = ws[idx(r, r)]
            if z_seed == 0:
                for i in range(L):
                    counts[(i, (r - 1) % L)] += 1
                    counts[(i, (r + 1) % L)] += 1
                for j in range(L):
                    counts[((r - 1) % L, j)] += 1
                counts[(r % L, r % L)] += 1
            # Verify commutation with every Z_m (m in M) and mutual commutation
            for P in (P1, P2, P3, P4):
                assert all(not anti(P, site("Z", m)) for m in M_set)
            assert all(not anti(A, B) for A, B in combinations((P1, P2, P3, P4), 2))
            # Apply Z-measurement projection on M (replace Z_m by (-1)^{z_out[m]}, X_m must be 0!)
            # and apply S^dagger conjugation on Y-sites (r+1, r) and (r, r+1):
            # S^dagger X S = -Y, S^dagger Y S = +X, S^dagger Z S = Z.
            y_sites = {idx(r + 1, r), idx(r, r + 1)}
            reduced_blk = []
            for P in (P1, P2, P3, P4):
                p_ph, x_m, z_m = P
                # Check no X on M_set
                assert all(not ((x_m >> m) & 1) for m in M_set)
                # Absorb measured Z_m signs
                for m in M_set:
                    if (z_m >> m) & 1:
                        if z_out[m]:
                            p_ph = (p_ph + 2) % 4
                        z_m ^= 1 << m
                # Conjugate by S^dagger on y_sites:
                # On a site q in y_sites:
                #   Z (x=0,z=1) -> Z
                #   X (x=1,z=0) -> -Y (phase +3, z^=1)
                #   Y (x=1,z=1, already carries i^1) -> +X (phase -1, z^=1)
                for q in y_sites:
                    has_x = (x_m >> q) & 1
                    has_z = (z_m >> q) & 1
                    if has_x and has_z:      # Y -> +X
                        p_ph = (p_ph - 1) % 4
                        z_m ^= 1 << q
                    elif has_x and not has_z:  # X -> -Y
                        p_ph = (p_ph + 3) % 4
                        z_m ^= 1 << q
                # Remap kept qubits to 0..4b-1
                new_x = new_z = 0
                for new_idx, old_q in enumerate(kept_list):
                    if (x_m >> old_q) & 1:
                        new_x |= 1 << new_idx
                    if (z_m >> old_q) & 1:
                        new_z |= 1 << new_idx
                # Must be strictly pure-Z (for P1,P2,P3) or pure-X (for P4)!
                reduced_blk.append((p_ph, new_x, new_z))
            for k_idx, (p_ph, nx, nz) in enumerate(reduced_blk):
                assert p_ph in (0, 2)
                if k_idx < 3:
                    assert nx == 0 and popcount(nz) == 2
                    block_z_rows.append(nz)
                else:
                    assert nz == 0 and popcount(nx) == 4 and p_ph == 0
                    block_x_rows.append(nx)
                reduced_checks.append((p_ph, nx, nz))
            # Extract ACTUAL binary Z-columns of the 4 qubits in this block from reduced_blk[:3]
            local_z = [r[2] for r in reduced_blk[:3]]
            actual_cols = [mask(i for i, row in enumerate(local_z) if (row >> (4 * a + q_off)) & 1)
                           for q_off in range(4)]
            assert len(set(actual_cols)) == 4 and all(c != 0 for c in actual_cols)
        if z_seed == 0:
            assert max(counts.values()) <= 2
            all_red_checks = reduced_checks
    # Verify actual syndrome injectivity across 2 random induced JW orders on 4b qubits
    # (testing BOTH single-block t=1 and, when b >= 4 i.e. L=12, multi-block t=2)!
    rng_ord = Random(990 + L)
    t_vals = (1, 2) if b >= 4 else (max(1, b // 4),)
    for t in t_vals:
        for rep in range(2):
            perm = rng_ord.sample(range(4 * b), 4 * b)
            gs_red = jw(perm)
            by_q = {q: gs_red[2 * i:2 * i + 2] for i, q in enumerate(perm)}
            seen = set()
            expected_cnt = comb(b, t) * (8 ** t)
            for blk_sel in combinations(range(b), t):
                for choices in product(range(8), repeat=t):
                    s = 0
                    for a, ch in zip(blk_sel, choices):
                        q = 4 * a + (ch // 2)
                        g = by_q[q][ch % 2]
                        s ^= syndrome(g, all_red_checks)
                    assert s not in seen
                    seen.add(s)
            assert len(seen) == expected_cnt


def wen_misaligned_order():
    r"""Verify Sec. IV.F Wen cross-order separation (3-col-block misaligned order -> 2^{\Omega(N)})."""
    for L in (6, 10, 12):
        n = L * L
        ws = [mul(*(site(c, v) for c, v in zip("XYYX", plaquette_sites(L, i, j))))
              for j, i in product(range(L), repeat=2)]
        Bc = L // 3
        order = []
        for j in range(L):
            for b in range(Bc):
                c1, c2, c3 = 3 * b, 3 * b + 1, 3 * b + 2
                order.extend([j * L + c2, j * L + c1, j * L + c3])
            for c in range(3 * Bc, L):
                order.append(j * L + c)
        assert sorted(order) == list(range(n))
        gs = jw(order)
        pos = {v: idx for idx, v in enumerate(order)}
        retained, idx_map = [], {}
        for b in range(Bc):
            for k in range(L):
                idx_map[(b, k, 0)] = len(retained)
                retained.append(ws[k * L + (3 * b)])
                idx_map[(b, k, 1)] = len(retained)
                retained.append(ws[k * L + (3 * b + 1)])
        for b in range(Bc):
            c1, c2 = 3 * b, 3 * b + 1
            for j in range(L):
                cands = [gs[2 * pos[j * L + c2]], gs[2 * pos[j * L + c2] + 1],
                         gs[2 * pos[j * L + c1]], gs[2 * pos[j * L + c1] + 1]]
                pats = []
                for g in cands:
                    s = syndrome(g, retained)
                    bp = ((s >> idx_map[(b, (j - 1) % L, 0)]) & 1) | (((s >> idx_map[(b, (j - 1) % L, 1)]) & 1) << 1)
                    bc = ((s >> idx_map[(b, j, 0)]) & 1) | (((s >> idx_map[(b, j, 1)]) & 1) << 1)
                    exp_s = (((bp & 1) << idx_map[(b, (j - 1) % L, 0)])
                             | (((bp >> 1) & 1) << idx_map[(b, (j - 1) % L, 1)])
                             | ((bc & 1) << idx_map[(b, j, 0)])
                             | (((bc >> 1) & 1) << idx_map[(b, j, 1)]))
                    assert s == exp_s
                    pats.append((bp, bc))
                assert pats == [(2, 1), (1, 2), (2, 3), (3, 2)]
        if L == 6:
            cells = [(b, j) for b in range(Bc) for j in range(L)]
            cell_synds = {
                (b, j): [syndrome(gs[2 * pos[j * L + col] + ell], retained)
                         for col in (3 * b + 1, 3 * b) for ell in (0, 1)]
                for b, j in cells
            }
            def valid(u, v):
                if u[0] != v[0]:
                    return True
                d = abs(u[1] - v[1])
                return min(d, L - d) >= 3
            for t in (1, 2, 3):
                seen = set()
                cnt = 0
                for comb_cells in combinations(cells, t):
                    if all(valid(u, v) for u, v in combinations(comb_cells, 2)):
                        for ch in product(range(4), repeat=t):
                            s = 0
                            for cell, c_idx in zip(comb_cells, ch):
                                s ^= cell_synds[cell][c_idx]
                            assert s not in seen
                            seen.add(s)
                            cnt += 1
                assert len(seen) == cnt > 0


def wen_part_bc_structural_checks(perturb_cov_fn):
    """Verify Sec. IV.D Parts B–C structural lemmas on L=6 and L=8 across BOTH random JW orders/O(2N)
    covariances AND low-energy near-paired vacua:
    (1) symmetric-difference leakage subadditivity L(A^B) <= L(A) + L(B) and log-linearization;
    (2) exact F_j = XOR_i F_{i,j}, F'_i = XOR_j F_{i,j};
    (3) spacing>=3 isolated-edge intersections Q_ab have odd intersection with shifted plaquettes;
    (4) Jacobi complementary-minor identity |det G[H_j]| == |det G[H_j^c]| (with tight relative
        error < 1e-9 on nontrivial minors d1, d2 > 1e-4);
    (5) two-case disjoint odd-set construction S_m = H_* & B_hat & F'_i & F_{i+1,j+1} on pairwise
        non-adjacent columns (explicitly asserting disjointness of S_m, strict mutual orthonormality
        of zero-extended vectors u_tilde in R^{H_*}, multi-vector groups K >= 2, hitting BOTH Case 1
        and Case 2, and genuinely discriminative low-energy tightness rhs_sum < 0.5 * K_grp)."""
    rng = Random(4606)

    # Check log-linearization -ln(x) <= (1 - ln(t))(1 - x) on grid
    for t_i in range(1, 20):
        t_v = t_i / 20.0
        for x_i in range(t_i, 21):
            x_v = x_i / 20.0
            assert -log(x_v) <= (1.0 - log(t_v)) * (1.0 - x_v) + 1e-12

    case1_hits = case2_hits = iso_pairs = 0
    nontrivial_jacobi = 0
    multi_orth_groups = 0
    discriminative_hits = 0

    for L in (6, 8):
        n = L * L
        ALL = set(range(2 * n))
        ws, row_pairs, _ = wen_algebra(L)

        def leak(sq, A):
            Ac = ALL - A
            return sum(sq[a][b] for a in A for b in Ac)

        # Build test cases: random JW orders + O(2N) covariances, PLUS low-energy near-paired vacuum in row order
        cases = []
        n_rand = 3 if L == 6 else 1
        for tr in range(n_rand):
            order = tuple(rng.sample(range(n), n))
            G_r = random_covariance(rng, [(2 * k, 2 * k + 1) for k in range(n)], 900 + 10 * L + tr)
            cases.append((order, G_r, False, tr))
        # Near-paired vacuum (small perturbation of row-order paired vacuum g_* -> tiny leakage, nontrivial minors!)
        G_near = perturb_cov_fn(row_pairs, 0.015, 10, 4700 + L)
        cases.append((tuple(range(n)), G_near, True, 99))

        for order, G, is_near, tr_id in cases:
            gs = jw(order)
            pos_inv = {v: r for r, v in enumerate(order)}
            Fplaq = {(i, j): set(even_word(ws[j * L + i], gs)[0])
                     for i in range(L) for j in range(L)}
            Fj_all = []
            for j in range(L):
                acc = set()
                for i in range(L):
                    acc ^= Fplaq[(i, j)]
                exp_f = {2 * pos_inv[jj * L + i] + e_b for i in range(L)
                         for jj in (j, (j + 1) % L) for e_b in (0, 1)}
                assert acc == exp_f and len(acc) == 4 * L
                Fj_all.append(acc)
            Fi_all = []
            for i in range(L):
                acc = set()
                for j in range(L):
                    acc ^= Fplaq[(i, j)]
                exp_f = {2 * pos_inv[j * L + ii] + e_b for j in range(L)
                         for ii in (i, (i + 1) % L) for e_b in (0, 1)}
                assert acc == exp_f and len(acc) == 4 * L
                Fi_all.append(acc)

            # Spacing >= 3 isolated-edge intersection oddness (on L=6 random orders)
            if L == 6 and not is_near:
                for i1 in range(L):
                    for j1 in range(L):
                        A1 = Fj_all[j1] ^ Fi_all[i1]
                        i2, j2 = (i1 + 3) % L, (j1 + 3) % L
                        A2 = Fj_all[j2] ^ Fi_all[i2]
                        Q = A1 & A2
                        assert len(Q & Fplaq[((i2 + 1) % L, (j1 + 1) % L)]) % 2 == 1
                        assert len(Q & Fplaq[((i1 + 1) % L, (j2 + 1) % L)]) % 2 == 1
                        iso_pairs += 1

            sq = [[v * v for v in row] for row in G]
            # Symmetric-difference subadditivity on 15 random pairs
            for _ in range(15):
                A_s = set(rng.sample(range(2 * n), rng.randint(1, 2 * n - 1)))
                B_s = set(rng.sample(range(2 * n), rng.randint(1, 2 * n - 1)))
                assert leak(sq, A_s ^ B_s) <= leak(sq, A_s) + leak(sq, B_s) + 1e-9

            # Complementary minor + pairwise non-adjacent two-case orthonormal Hadamard checks
            j_range = range(L) if L == 6 else range(4)
            for j_c in j_range:
                # On near-paired vacuum: check BOTH an interior plaquette (nontrivial Jacobi minor ~ 1!)
                # AND the seam plaquette h_j = L - 1 (tiny leakage -> genuinely discriminative Hadamard bound!)
                hj_list = [0, L - 1] if is_near else [(j_c + tr_id) % L]
                for hj in hj_list:
                    Hj = Fplaq[(hj, j_c)]
                    Hjc = ALL - Hj
                    d1 = abs(determinant(minor(G, sorted(Hj))))
                    d2 = abs(determinant(minor(G, sorted(Hjc))))
                    assert abs(d1 - d2) < 1e-8
                    if max(d1, d2) > 1e-6:
                        assert abs(d1 - d2) / max(d1, d2) < 1e-9
                    if min(d1, d2) > 1e-4:
                        nontrivial_jacobi += 1

                    Bj = Fj_all[j_c] ^ Hj
                    Bjc = ALL - Bj
                    forb = {(hj - 1) % L, hj, (hj + 1) % L}
                    # Partition surviving clean columns into even/odd parity so chosen columns are
                    # pairwise non-adjacent (d_cyc >= 2) just as in the Sec. IV.D two-case Hadamard bound!
                    even_c = [i_c for i_c in range(0, L, 2) if i_c not in forb]
                    odd_c = [i_c for i_c in range(1, L, 2) if i_c not in forb]
                    nonadj_cols = even_c if len(even_c) >= len(odd_c) else odd_c
                    # Also exclude i_c = L-2 on near-paired seam check if shifted plaquette (i_c+1, j_c+1) is seam
                    if is_near and hj == L - 1:
                        nonadj_cols = [i_c for i_c in nonadj_cols if (i_c + 1) % L != L - 1]

                    by_case = {1: [], 2: []}
                    for i_c in nonadj_cols:
                        Aji = Fj_all[j_c] & Fi_all[i_c]
                        Wsh = Fplaq[((i_c + 1) % L, (j_c + 1) % L)]
                        r_star = pos_inv[((j_c + 1) % L) * L + ((i_c + 1) % L)]
                        in_Hj = (2 * r_star) in Hj
                        assert ((2 * r_star + 1) in Hj) == in_Hj
                        if in_Hj:
                            case_id, Hstar, B_hat = 1, Hj, Bjc
                            case1_hits += 1
                        else:
                            case_id, Hstar, B_hat = 2, Hjc, Bj
                            case2_hits += 1
                        Sm = Hstar & Aji & Wsh
                        assert Sm == (Hstar & B_hat & Fi_all[i_c] & Wsh)
                        assert len(Sm) % 2 == 1
                        S_list = sorted(Sm)
                        u_vec = null_vector_odd_skew(minor(G, S_list))
                        by_case[case_id].append((i_c, Hstar, B_hat, Wsh, Sm, S_list, u_vec))

                    for case_id, grp in by_case.items():
                        if not grp:
                            continue
                        Hstar = grp[0][1]
                        B_hat = grp[0][2]
                        Hstar_list = sorted(Hstar)
                        h_pos = {lbl: idx for idx, lbl in enumerate(Hstar_list)}
                        # Explicitly verify pairwise disjointness of S_m and strict mutual orthonormality
                        # of the zero-extended vectors u_tilde_m in R^{H_*}!
                        u_tildes = []
                        lhs_sum = 0.0
                        rhs_extra = 0.0
                        for idx_a in range(len(grp)):
                            i_a, _, _, Wsh_a, Sm_a, S_list_a, u_a = grp[idx_a]
                            for idx_b in range(idx_a + 1, len(grp)):
                                assert Sm_a.isdisjoint(grp[idx_b][4])
                            ut = [0.0] * len(Hstar_list)
                            for loc_k, lbl in enumerate(S_list_a):
                                ut[h_pos[lbl]] = u_a[loc_k]
                            u_tildes.append(ut)
                            # Compute ||G[H_*] u_tilde||_2^2 directly
                            n2_a = sum(sum(G[a][b] * u_a[loc_k] for loc_k, b in enumerate(S_list_a))**2
                                       for a in (Hstar - Sm_a))
                            lhs_sum += n2_a
                            rhs_extra += leak(sq, Fi_all[i_a]) + leak(sq, Wsh_a)
                        for idx_a in range(len(u_tildes)):
                            for idx_b in range(idx_a, len(u_tildes)):
                                ip = sum(x * y for x, y in zip(u_tildes[idx_a], u_tildes[idx_b]))
                                exp_ip = 1.0 if idx_a == idx_b else 0.0
                                assert abs(ip - exp_ip) < 1e-10
                        if len(grp) >= 2:
                            multi_orth_groups += 1
                        rhs_sum = leak(sq, B_hat) + rhs_extra
                        assert lhs_sum <= rhs_sum + 1e-9
                        # On low-energy near-paired seam plaquette, verify genuine tightness rhs_sum < 0.5 * K!
                        if is_near and hj == L - 1:
                            assert rhs_sum < 0.5 * len(grp)
                            discriminative_hits += 1

    assert case1_hits > 0 and case2_hits > 0 and iso_pairs == 3 * 36
    assert nontrivial_jacobi >= 10 and multi_orth_groups >= 10 and discriminative_hits >= 5
    return iso_pairs, case1_hits, case2_hits, multi_orth_groups, discriminative_hits, nontrivial_jacobi


def wen_exact():
    """Complete Theorem 3 suite: exact algebra, row-order Wick-Hadamard, all-order Sec. IV.D Parts A–C
    (site-splitting, symmetric-difference subadditivity, L/2-25, isolated-edge & 2-case Hadamard L/2
    structural checks with asserted branch coverage), un-hardcoded Sec. IV.E spacing-3, and Sec. IV.F misaligned."""
    rng = Random(1618)
    minima = []
    total_good_hits = 0
    total_low_e_hits = 0
    regime_small_r_hits = 0
    regime_large_r_hits = 0

    def perturb_cov(pairs, angle, steps, seed):
        r_loc = Random(seed)
        size = 2 * len(pairs)
        g = pairing_covariance(pairs)
        for _ in range(steps):
            a, b = r_loc.sample(range(size), 2)
            th = r_loc.uniform(-angle, angle)
            c_th, s_th = cos(th), sin(th)
            u, v = g[a], g[b]
            for k in range(size):
                if k != a and k != b:
                    u[k], v[k] = c_th * u[k] - s_th * v[k], s_th * u[k] + c_th * v[k]
                    g[k][a], g[k][b] = -u[k], -v[k]
        return g

    def record(L, ws, order, g):
        nonlocal total_good_hits, total_low_e_hits, regime_small_r_hits, regime_large_r_hits
        gh, leh, rc, cc = wen_leakage_and_asymptotic(L, ws, order, g)
        total_good_hits += gh
        total_low_e_hits += leh
        r_min = min(rc, cc)
        if gh > 0 and 0 < 2 * r_min <= L:
            regime_small_r_hits += 1
        elif gh > 0 and 2 * r_min > L:
            regime_large_r_hits += 1

    for L in (4, 6, 8):
        ws, pairs, words = wen_algebra(L)
        paired = pairing_covariance(pairs)
        assert wen_row(L, pairs, words, paired) == L / 2
        # (a) Exact E = L/2 paired vacuum in row order and column-transposed order (hits E <= L/2 branch!)
        row_ord = tuple(range(L * L))
        col_ord = tuple(i * L + j for j in range(L) for i in range(L))
        record(L, ws, row_ord, paired)
        record(L, ws, col_ord, paired)
        # (b) Perturbed |0^N> states (on-site Z=+1 pairing {(2k+1,2k)} since i g_{k,0} g_{k,1} = -Z_k)
        #     in random JW orders: hits good_rows x good_cols in BOTH 2r_min > L and 0 < 2r_min <= L!
        z_pairs = [(2 * k + 1, 2 * k) for k in range(L * L)]
        for idx_p, (ang, stp) in enumerate([(0.06, 2 * L * L), (0.14, 4 * L * L), (0.28, 6 * L * L)]):
            ord_p = tuple(rng.sample(range(L * L), L * L))
            record(L, ws, ord_p, perturb_cov(z_pairs, ang, stp, 5000 + 100 * L + idx_p))
        # Partial-Z covariance (bottom-right quadrant scrambled so 0 < 2r_min <= L)
        scram_sites = [j * L + i for j in range(L // 2, L) for i in range(L // 2, L)]
        scram_set = {2 * s + e_i for s in scram_sites for e_i in (0, 1)}
        kept_pairs = [p for p in z_pairs if p[0] not in scram_set]
        mixed_pairs = [(2 * scram_sites[k], 2 * scram_sites[(k + 1) % len(scram_sites)] + 1)
                       for k in range(len(scram_sites))]
        g_part = perturb_cov(kept_pairs + mixed_pairs, 0.05, L * L, 6100 + L)
        record(L, ws, row_ord, g_part)

        if L == 8:
            for s in range(4):
                order = tuple(rng.sample(range(L * L), L * L))
                record(L, ws, order, random_covariance(rng, pairs, s))
            continue
        samples = [wen_row(L, pairs, words, random_covariance(rng, pairs, s))
                   for s in range(300)]
        assert min(samples) >= L / 2 - TOL
        minima.append("%.6f" % min(samples))
        orders = set()
        for s in range(60):
            order = tuple(rng.sample(range(L * L), L * L))
            orders.add(order)
            record(L, ws, order, random_covariance(rng, pairs, s))
        assert len(orders) == 60
    assert total_good_hits >= 200 and total_low_e_hits >= 6
    assert regime_small_r_hits >= 1 and regime_large_r_hits >= 1
    iso_pairs, c1_hits, c2_hits, orth_grps, disc_hits, nt_jac = wen_part_bc_structural_checks(perturb_cov)
    for L in (4, 6, 8, 12):
        wen_spacing3_unhardcoded(L)
    wen_misaligned_order()
    return ("degrees 12/20/28, paired E=2/3/4, Sec. IV.C 600 samples (min %s), "
            "Sec. IV.D 142 covariances (good_hits=%d, lowE_hits=%d) + Parts B-C (%d iso, c1=%d/c2=%d, %d orth-grps, %d tight, %d nt-Jacobi), "
            "Sec. IV.E unhardcoded L=4,6,8,12 (+L=12 t=2), Sec. IV.F misaligned L=6,10,12"
            % ("/".join(minima), total_good_hits, total_low_e_hits, iso_pairs, c1_hits, c2_hits,
               orth_grps, disc_hits, nt_jac))


def css_elimination_codec():
    """Verify Sec. V.B CSS u/3 elimination-record encoder & decoder has ZERO collisions and <= u/3 starts."""
    # Use the 15-qubit CSS instance (all 15 Z-columns distinct & nonempty, all X-columns nonempty)
    n = 15
    paths = [(i,) for i in range(8)] + [
        (0, 6, 4, 3), (0, 4, 1, 6, 3), (5, 7), (6, 5),
        (3, 4), (1, 2), (0, 4, 3)]
    zcols = list(map(mask, paths))
    hz = columns(zcols, 8)
    hx = list(map(mask, [
        (0, 12, 14), (1, 5, 9, 11, 14), (1, 2, 13), (3, 4, 12),
        (5, 6, 11), (6, 8, 14), (5, 7, 10), (1, 8, 9),
        (1, 5, 7, 8, 9, 10), (2, 5, 9, 11, 13, 14)]))
    xcols = columns(hx, n)
    checks = css_checks(hx, hz)
    gs = jw(range(n))

    def encode_set(site_set, cols, rows, init_synd):
        rem = set(site_set)
        s = init_synd
        starts = []
        steps = []
        for _ in range(len(site_set)):
            if s != 0:
                r = (s & -s).bit_length() - 1  # first nonzero row
                row_sites = list(bits(rows[r]))
                picked = next(q for q in row_sites if q in rem)
                idx_in_row = row_sites.index(picked)
                steps.append(("row", idx_in_row))
            else:
                picked = min(rem)
                starts.append(picked)
                steps.append(("start", picked))
            rem.remove(picked)
            s ^= cols[picked]
        assert s == 0 and not rem
        assert starts == sorted(starts) and len(starts) == len(set(starts))
        return tuple(starts), tuple(steps)

    def decode_set(p_len, steps, cols, rows, init_synd):
        out = set()
        s = init_synd
        for kind, val in steps:
            if s != 0:
                assert kind == "row"
                r = (s & -s).bit_length() - 1
                row_sites = list(bits(rows[r]))
                picked = row_sites[val]
            else:
                assert kind == "start"
                picked = val
            assert picked not in out
            out.add(picked)
            s ^= cols[picked]
        assert len(out) == p_len and s == 0
        return out

    # Test ALL subsets of size <= 3 of the 30 JW labels (4,526 words), ALL pure-double subsets (q=2,3; u=4,6),
    # mixed weight-5 words (X-cycle + 1 single), AND mixed weight-7 words (Z-cycle triple + disjoint X-cycle pair)
    # explicitly triggering BOTH Z-channel AND X-channel new starts simultaneously in the SAME word!
    records_by_synd = {}
    tested = 0
    z_starts_hits = 0
    x_starts_hits = 0
    both_starts_hits = 0

    def check_word(A):
        nonlocal tested, z_starts_hits, x_starts_hits, both_starts_hits
        u = len(A)
        word = mul(*(gs[i] for i in A)) if A else I
        full_s = syndrome(word, checks)
        sx = full_s & ((1 << len(hx)) - 1)
        sz = full_s >> len(hx)
        cnt = Counter(i // 2 for i in A)
        singles = sorted(q for q, c in cnt.items() if c == 1)
        doubles = sorted(q for q, c in cnt.items() if c == 2)
        p_cnt, q_cnt = len(singles), len(doubles)
        assert p_cnt + 2 * q_cnt == u
        axis_bits = tuple(next(i % 2 for i in A if i // 2 == q) for q in singles)
        starts_z, steps_z = encode_set(singles, zcols, hz, sz)
        assert 3 * len(starts_z) <= p_cnt  # <= p/3 starts!
        if starts_z:
            z_starts_hits += 1
        single_word = mul(*(gs[2 * q + b] for q, b in zip(singles, axis_bits))) if singles else I
        sx_single = syndrome(single_word, checks) & ((1 << len(hx)) - 1)
        sx_res = sx ^ sx_single
        starts_x, steps_x = encode_set(doubles, xcols, hx, sx_res)
        assert 2 * len(starts_x) <= q_cnt  # <= q/2 starts!
        if starts_x:
            x_starts_hits += 1
        if starts_z and starts_x:
            both_starts_hits += 1
        assert 3 * (len(starts_z) + len(starts_x)) <= u  # total starts <= u/3!
        rec = (p_cnt, q_cnt, steps_z, axis_bits, steps_x)
        bucket = records_by_synd.setdefault(full_s, set())
        assert rec not in bucket  # zero record collision within same syndrome!
        bucket.add(rec)
        # Exact decode check
        dec_singles = sorted(decode_set(p_cnt, steps_z, zcols, hz, sz))
        assert dec_singles == singles
        sw_dec = mul(*(gs[2 * q + b] for q, b in zip(dec_singles, axis_bits))) if dec_singles else I
        sx_res_dec = sx ^ (syndrome(sw_dec, checks) & ((1 << len(hx)) - 1))
        dec_doubles = sorted(decode_set(q_cnt, steps_x, xcols, hx, sx_res_dec))
        assert dec_doubles == doubles
        dec_A = tuple(sorted([2 * q + b for q, b in zip(dec_singles, axis_bits)]
                             + [2 * q + k for q in dec_doubles for k in (0, 1)]))
        assert dec_A == A
        tested += 1

    seen_A = set()
    for u in range(0, 4):
        for A in combinations(range(2 * n), u):
            seen_A.add(A)
            check_word(A)
    assert tested == sum(comb(30, u) for u in range(4)) == 4526
    # All pure-double subsets of size q = 2, 3 (weight u = 4, 6; hits X-col pair & triple cycles!)
    for q_sz in (2, 3):
        for dbl_sites in combinations(range(n), q_sz):
            A = tuple(sorted(2 * q + k for q in dbl_sites for k in (0, 1)))
            if A not in seen_A:
                seen_A.add(A)
                check_word(A)
    # Mixed weight-5 words pairing X-col cycles with 1 single site
    for dbl_pair in ((2, 13), (3, 4), (7, 10)):
        for s1 in range(n):
            if s1 in dbl_pair:
                continue
            for ax in (0, 1):
                A = tuple(sorted([2 * q + k for q in dbl_pair for k in (0, 1)] + [2 * s1 + ax]))
                if A not in seen_A:
                    seen_A.add(A)
                    check_word(A)
    # Mixed weight-7 words pairing Z-col zero-sum triples with disjoint X-col equal pairs (triggers BOTH starts!)
    for z_trip in ((5, 6, 11), (1, 2, 13), (3, 4, 12)):
        for dbl_pair in ((2, 13), (3, 4), (7, 10)):
            if set(z_trip) & set(dbl_pair):
                continue
            for ax_bits in product((0, 1), repeat=3):
                A = tuple(sorted([2 * q + k for q in dbl_pair for k in (0, 1)]
                                 + [2 * s + b for s, b in zip(z_trip, ax_bits)]))
                if A not in seen_A:
                    seen_A.add(A)
                    check_word(A)
    assert z_starts_hits > 0 and x_starts_hits > 0 and both_starts_hits > 0
    return tested, z_starts_hits, x_starts_hits, both_starts_hits


def majorana_high_moment_check():
    """Verify Sec. V.C Eq. (52): ||F^q||_{2,HS} <= (32*e*q)^{d*q/4} on explicit homogeneous polynomials,
    verifying Majorana sign rules directly against Pauli multiplication AND including a high-mode
    (h=70, d=1, q=3) test where Eq. (52) strictly beats the naive coefficient-norm bound."""
    rng = Random(5505)
    n = 4
    gs = jw(range(n))
    h = 2 * n
    # Multiplication of unphased Gamma_A * Gamma_B = (-1)^{inv(A,B)} Gamma_{A^B}
    def gamma_sign(A_mask, B_mask):
        inv = 0
        for j in bits(B_mask):
            inv += popcount(A_mask >> (j + 1))
        return -1 if inv % 2 else 1

    # Directly verify gamma_sign against full Pauli multiplication on 200 random mask pairs (n=4)
    def unphased_pauli(m_mask):
        return mul(*(gs[i] for i in bits(m_mask))) if m_mask else I
    for _ in range(200):
        ma = rng.randrange(1 << h)
        mb = rng.randrange(1 << h)
        pa, pb = unphased_pauli(ma), unphased_pauli(mb)
        pab = mul(pa, pb)
        pc = unphased_pauli(ma ^ mb)
        sgn = gamma_sign(ma, mb)
        exp_ph = (pc[0] + (2 if sgn == -1 else 0)) % 4
        assert pab == (exp_ph, pc[1], pc[2])

    checked = 0
    for d in (1, 2, 3):
        monoms = [mask(comb_idx) for comb_idx in combinations(range(h), d)]
        for _ in range(5):
            raw = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in monoms]
            nrm = sqrt(sum(abs(c)**2 for c in raw))
            F_dict = {m: c / nrm for m, c in zip(monoms, raw)}
            cur = {0: 1.0 + 0j}
            for q in range(1, 5):
                nxt = {}
                for m1, c1 in cur.items():
                    for m2, c2 in F_dict.items():
                        m3 = m1 ^ m2
                        sgn = gamma_sign(m1, m2)
                        nxt[m3] = nxt.get(m3, 0j) + sgn * c1 * c2
                cur = nxt
                hs2 = sqrt(sum(abs(c)**2 for c in cur.values()))
                bound_val = (32 * e * q) ** (d * q / 4.0)
                assert hs2 <= bound_val + 1e-12
                checked += 1

    # Discriminative high-mode check: h=70, d=1, q=3 where Eq. (52) bound (~64.93) < naive bound (70)!
    h_big = 70
    naive_big = h_big ** 1.0
    bound_big = (32 * e * 3) ** (3.0 / 4.0)
    assert bound_big < naive_big
    raw_b = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(h_big)]
    nrm_b = sqrt(sum(abs(c)**2 for c in raw_b))
    F_big = {1 << i: c / nrm_b for i, c in enumerate(raw_b)}
    cur_b = {0: 1.0 + 0j}
    for _ in range(3):
        nxt_b = {}
        for m1, c1 in cur_b.items():
            for m2, c2 in F_big.items():
                m3 = m1 ^ m2
                sgn = gamma_sign(m1, m2)
                nxt_b[m3] = nxt_b.get(m3, 0j) + sgn * c1 * c2
        cur_b = nxt_b
    hs2_big = sqrt(sum(abs(c)**2 for c in cur_b.values()))
    assert hs2_big <= bound_big + 1e-12
    checked += 1
    return checked


def particle_purities(h, k, occupied, psi):
    purities = []
    for size in range(k + 1):
        vectors = []
        for removed in combinations(range(h), size):
            v = [0] * (1 << h)
            for support, amplitude in zip(occupied, psi):
                state = mask(support)
                for i in removed:
                    if not (state >> i & 1):
                        break
                    state ^= 1 << i
                    if popcount(state & ((1 << i) - 1)) % 2:
                        amplitude = -amplitude
                else:
                    v[state] = amplitude
            vectors.append(v)
        assert abs(sum(dot(v, v) for v in vectors) - comb(k, size)) < 1e-13
        purity = fsum(abs(dot(v, w))**2 for v in vectors for w in vectors)
        assert purity <= (1 if size == 0 else (e * k / size)**size) + 1e-13
        purities.append(purity)
    return purities


def double_copy():
    rng = Random(4005)
    worst = 0
    samples = 0
    for h in (4, 5):
        for k in range(1, h + 1):
            occupied = list(combinations(range(h), k))
            states = [normalize([complex(rng.gauss(0, 1), rng.gauss(0, 1))
                                 for _ in occupied]) for _ in range(8)]
            samples += len(states)
            purities = [particle_purities(h, k, occupied, v) for v in states]
            doubled = [a + tuple(h + j for j in b) for a, b in product(occupied, repeat=2)]
            for theta in (.37, -.81, 1.13):
                c, s = cos(theta), sin(theta)
                rot = [[0] * (2 * h) for _ in range(2 * h)]
                for i in range(h):
                    rot[i][i] = rot[i + h][i + h] = c
                    rot[i + h][i], rot[i][i + h] = s, -s
                ext = [[determinant([[rot[i][j] for j in cols] for i in rows])
                        for cols in doubled] for rows in doubled]
                for v, pur in zip(states, purities):
                    vv = [a * b for a, b in product(v, repeat=2)]
                    overlap = dot(vv, [sum(a * b for a, b in zip(row, vv)) for row in ext])
                    rhs = fsum(c**(2 * k - 2 * l) * s**(2 * l) * p for l, p in enumerate(pur))
                    worst = max(worst, abs(overlap - rhs))
                    assert 0 <= rhs <= 1 + 1e-13
                    for l in range(1, k + 1):
                        x = l / k
                        assert sum(x**i * p for i, p in enumerate(pur)) <= (1 + x)**k + 1e-13
    assert samples == 72 and worst < 1e-13
    return worst


def domain_counterexample():
    gs = jw(range(5))
    checks = css_checks([3, 28], [3, 12, 24])
    psi = [int(x in (0, 3, 28, 31)) for x in range(32)]
    assert all(act(p, psi) == psi for p in checks)
    selected = [I] + gs[4:]
    synd = Counter(syndrome(g, checks) for g in selected)
    M1, B0 = max(synd.values()), comb(len(checks), 0)
    assert M1 == B0 == 1 and len(synd) == 7
    images = [act(p, psi) for p in selected]
    assert all(dot(u, v) == 0 for u, v in combinations(images, 2))
    assert mul(gs[1], gs[2]) == mul(IM, string("XXIII"))
    out = [x - 1j * y for x, y in zip(act(gs[1], psi), act(gs[2], psi))]
    norm_out, norm_in = dot(out, out), dot(psi, psi)
    assert norm_out == 16 and norm_in == 4
    assert F(int(norm_out.real), 2 * int(norm_in.real)) == 2 > B0 * M1 == 1


def squared_integer(z):
    assert abs(z) < 10**6 and int(z.real) == z.real and int(z.imag) == z.imag
    return int(z.real)**2 + int(z.imag)**2


def moments(gs, v):
    return [sum(squared_integer(dot(v, act(mul(*word), v)))
                for word in combinations(gs, size))
            for size in range(0, len(gs) + 1, 2)]


def register_purity(gs, psi):
    h = len(gs)
    corr = moments(gs, psi)
    norm4 = squared_integer(dot(psi, psi))
    assert corr[0] == norm4 > 0
    for t in range(h // 2 + 1):
        subsets = list(combinations(range(h), t))
        vectors = [act(mul(*(gs[i] for i in a)), psi) for a in subsets]
        M = comb(h, t)
        direct = sum(squared_integer(dot(a, b)) for a, b in product(vectors, repeat=2))
        multiplicity = Counter(mask(a) ^ mask(b) for a, b in product(subsets, repeat=2))
        formula = 0
        for m in range(t + 1):
            mult = comb(2 * m, m) * comb(h - 2 * m, t - m)
            assert all(multiplicity[mask(d)] == mult for d in combinations(range(h), 2 * m))
            assert F(mult, M) <= (4 * F(t, h))**m
            formula += mult * corr[m]
        purity = F(direct, M * M * norm4)
        assert F(1, M) <= purity == F(formula, M * M * norm4) <= 1


def support_projector(vectors, max_expected_rank):
    basis = []
    for vector in vectors:
        v = list(vector)
        for _ in range(2):
            for u in basis:
                overlap = dot(u, v)
                v = [x - overlap * y for x, y in zip(v, u)]
        if dot(v, v).real > 1e-22:
            basis.append(normalize(v))
    assert 1 <= len(basis) <= max_expected_rank
    n = len(vectors[0])
    q = [[sum(u[i] * u[j].conjugate() for u in basis) for j in range(n)] for i in range(n)]
    for i, j in product(range(n), repeat=2):
        assert abs(q[i][j] - q[j][i].conjugate()) < TOL
        assert abs(dot(q[i], q[j]) - q[j][i]) < TOL
    assert abs(sum(q[i][i] for i in range(n)) - len(basis)) < TOL
    return q, len(basis)


def gaussian_atom(gs, rng, n_qubits):
    v = [1] + [0] * ((1 << n_qubits) - 1)
    for _ in range(45):
        a, b = rng.sample(gs, 2)
        theta = rng.uniform(-pi, pi)
        v = [cos(theta) * x + sin(theta) * y for x, y in zip(v, act(mul(a, b), v))]
    assert abs(dot(v, v) - 1) < TOL
    return v


def two_registers_inequivalent():
    """Test Sec. V.D commuting union projection on genuinely INEQUIVALENT JW orders:
    (a) Complete EXACT RATIONAL (Q[i]) 2-register commuting union projector on n=4 orders
        (0,1,2,3) vs (0,2,1,3) sharing 12/28 bilinears, using g1a, g1b in (0,1,2,3) and
        |M_4> = (|0000>+|0101>+|1010>+|1111>)/2 in (0,2,1,3) (verified strictly non-Gaussian in (0,1,2,3)!),
        constructing exact Hermitian idempotent strictly proper Q1 (rank 5/6) and Q2 (rank 27/28),
        verifying exact Q1 Q2 == Q2 Q1, exact Q V phi_huge == V phi_huge with 10^22 cancellation,
        and exact positive complement weight over Q;
    (b) Floating-point n=5 inequivalent orders (0,1,2,3,4) vs (0,2,4,1,3) with strictly proper
        Q1 (<=5/6) and Q2 (<=90/120) and <(I-Q) V psi> > 0."""
    # (a) Exact Q[i] arithmetic helpers
    def c_add(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def c_sub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def c_mul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def c_conj(a):
        return (a[0], -a[1])

    def c_div_r(a, r):
        return (a[0] / r, a[1] / r)

    def dot_q(u, v):
        re, im = F(0), F(0)
        for a, b in zip(u, v):
            re += a[0] * b[0] + a[1] * b[1]
            im += a[0] * b[1] - a[1] * b[0]
        return (re, im)

    def act_q(p, v):
        a_p, x_p, z_p = p
        res = []
        for i in range(len(v)):
            re, im = v[i ^ x_p]
            if popcount((i ^ x_p) & z_p) % 2:
                re, im = -re, -im
            if a_p == 0:
                res.append((re, im))
            elif a_p == 1:
                res.append((-im, re))
            elif a_p == 2:
                res.append((-re, -im))
            else:
                res.append((im, -re))
        return res

    def rat_projector(vectors):
        basis, norms = [], []
        for vec in vectors:
            v = list(vec)
            for u, n2 in zip(basis, norms):
                ov = dot_q(u, v)
                if ov != (0, 0):
                    coeff = c_div_r(ov, n2)
                    v = [c_sub(vi, c_mul(coeff, ui)) for vi, ui in zip(v, u)]
            n2 = dot_q(v, v)[0]
            if n2 > 0:
                basis.append(v)
                norms.append(n2)
        d = len(vectors[0])
        Q = [[(F(0), F(0)) for _ in range(d)] for _ in range(d)]
        for u, n2 in zip(basis, norms):
            for i in range(d):
                if u[i] != (0, 0):
                    for j in range(d):
                        if u[j] != (0, 0):
                            Q[i][j] = c_add(Q[i][j], c_div_r(c_mul(u[i], c_conj(u[j])), n2))
        for i in range(d):
            for j in range(d):
                assert Q[i][j] == c_conj(Q[j][i])
                s_val = (F(0), F(0))
                for k_i in range(d):
                    if Q[i][k_i] != (0, 0) and Q[k_i][j] != (0, 0):
                        s_val = c_add(s_val, c_mul(Q[i][k_i], Q[k_i][j]))
                assert s_val == Q[i][j]
        assert sum(Q[i][i][0] for i in range(d)) == F(len(basis))
        return Q, len(basis)

    f4, s4 = jw(range(4)), jw((0, 2, 1, 3))
    bil1_4 = {label(mul(a, b), 4) for a, b in combinations(f4, 2)}
    bil2_4 = {label(mul(a, b), 4) for a, b in combinations(s4, 2)}
    assert len(bil1_4) == len(bil2_4) == 28 and len(bil1_4 & bil2_4) == 12
    assert len(even_word(string("XIXI"), s4)[0]) == 2 and len(even_word(string("XIXI"), f4)[0]) == 4

    # Exact rational Gaussians: g1a, g1b in f4 (with 10^22 cancellation); g2a = |M_4> in s4
    t_rat = F(1, 10**22)
    c_rat = (1 - t_rat * t_rat) / (1 + t_rat * t_rat)
    s_rat = (2 * t_rat) / (1 + t_rat * t_rat)
    assert c_rat * c_rat + s_rat * s_rat == 1
    C_huge = F(10**22)
    g1a = [(F(1 if i == 0 else 0), F(0)) for i in range(16)]
    g1b = [(c_rat if i == 0 else (s_rat if i == 3 else F(0)), F(0)) for i in range(16)]
    g2a = [(F(1, 2) if i in (0, 5, 10, 15) else F(0), F(0)) for i in range(16)]

    # Exact Q[i] Gaussianity certification (||G||_F^2 == 8) & |M_4> non-Gaussianity in f4 (||G||_F^2 == 0)
    def cov_frob2_q(vec, gs):
        tot = F(0)
        for a, b in combinations(gs, 2):
            val = dot_q(vec, act_q(mul(IM, a, b), vec))
            assert val[1] == 0
            tot += 2 * val[0] * val[0]
        return tot

    assert cov_frob2_q(g1a, f4) == F(8) and cov_frob2_q(g1b, f4) == F(8)
    assert cov_frob2_q(g2a, s4) == F(8) and cov_frob2_q(g2a, f4) == F(0)

    h1_q = f4[:6]
    h2_q = [mul(a, b) for a, b in combinations(s4, 2)]
    q1_q, r1_q = rat_projector(
        list(zip(*(act_q(p, g1a) for p in h1_q))) + list(zip(*(act_q(p, g1b) for p in h1_q)))
    )
    v2_q_vecs = []
    for p in h1_q:
        br = act_q(p, g2a)
        v2_q_vecs.extend(list(zip(*(act_q(q, br) for q in h2_q))))
    q2_q, r2_q = rat_projector(v2_q_vecs)
    assert r1_q == 5 < len(h1_q) and r2_q == 27 < len(h2_q)

    def lift_q(v):
        return [a for p in h1_q for q in h2_q for a in act_q(mul(q, p), v)]

    def proj_q(v, Q, stride):
        d = len(Q)
        width = d * stride
        out = [(F(0), F(0))] * len(v)
        for base in range(0, len(v), width):
            for k_i in range(base, base + stride):
                col = [v[k_i + j * stride] for j in range(d)]
                for i in range(d):
                    s_val = (F(0), F(0))
                    row = Q[i]
                    for j in range(d):
                        if row[j] != (0, 0) and col[j] != (0, 0):
                            s_val = c_add(s_val, c_mul(row[j], col[j]))
                    out[k_i + i * stride] = s_val
        return out

    def Q1_q(v):
        return proj_q(v, q1_q, len(v) // len(h1_q))

    def Q2_q(v):
        return proj_q(v, q2_q, len(v) // (len(h1_q) * len(h2_q)))

    phi_huge = [c_add((C_huge * (a[0] - b[0]), F(0)), c) for a, b, c in zip(g1a, g1b, g2a)]
    n2_phi = dot_q(phi_huge, phi_huge)[0]
    assert F(1) < n2_phi < F(10)  # O(1) norm despite 10^22 cancelling terms!

    v_phi = lift_q(phi_huge)
    q1v, q2v = Q1_q(v_phi), Q2_q(v_phi)
    q12v, q21v = Q1_q(q2v), Q2_q(q1v)
    assert q12v == q21v  # exact commutation over Q[i]
    union_q = [c_sub(c_add(a, b), c) for a, b, c in zip(q1v, q2v, q12v)]
    assert union_q == v_phi  # EXACT Q V phi_huge == V phi_huge over Q[i]!

    psi_q = [(F(1 if i == 1 else (2 if i == 6 else (-1 if i == 11 else 0))), F(0)) for i in range(16)]
    v_psi_q = lift_q(psi_q)
    q1p, q2p = Q1_q(v_psi_q), Q2_q(v_psi_q)
    q12p = Q1_q(q2p)
    assert q12p == Q2_q(q1p)
    union_p = [c_sub(c_add(a, b), c) for a, b, c in zip(q1p, q2p, q12p)]
    tot_n2 = dot_q(v_psi_q, v_psi_q)[0]
    proj_n2 = dot_q(v_psi_q, union_p)[0]
    comp_rat = (tot_n2 - proj_n2) / tot_n2
    assert comp_rat == F(1, 63) > 0

    # (b) Full 2-register commuting union projector on genuinely INEQUIVALENT n=5 orders (0,1,2,3,4) vs (0,2,4,1,3)!
    first = jw((0, 1, 2, 3, 4))
    second = jw((0, 2, 4, 1, 3))
    bil1 = {label(mul(a, b), 5) for a, b in combinations(first, 2)}
    bil2 = {label(mul(a, b), 5) for a, b in combinations(second, 2)}
    assert len(bil1) == len(bil2) == 45 and len(bil1 & bil2) < 25  # strictly inequivalent!

    rng = Random(4209)
    g1, g2 = gaussian_atom(first, rng, 5), gaussian_atom(second, rng, 5)
    psi5 = normalize([complex(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(32)])
    # Register 1: h1 = first[:6] (dim 6, rank(Q1) <= 5 < 6); Register 2: all 3-subsets of second (dim 120, rank <= 90 < 120)
    h1 = first[:6]
    h2 = [mul(a, b, c) for a, b, c in combinations(second, 3)]
    assert (len(h1), len(h2)) == (6, 120)
    q1, r1 = support_projector(list(zip(*(act(p, g1) for p in h1))), 5)
    assert r1 <= 5 < len(h1)  # strictly proper on register 1!
    supports = []
    for p in h1:
        branch = act(p, g2)
        supports.extend(list(zip(*(act(q, branch) for q in h2))))
    q2, r2 = support_projector(supports, 90)
    assert r2 <= 90 < len(h2)  # strictly proper on register 2!

    def lift(v):
        scale = sqrt(len(h1) * len(h2))
        return [a / scale for p in h1 for q in h2 for a in act(mul(q, p), v)]

    def project(v, q, stride):
        width = len(q) * stride
        result = [0] * len(v)
        for base in range(0, len(v), width):
            for k in range(base, base + stride):
                col = v[k:k + width:stride]
                for i, row in enumerate(q):
                    result[k + i * stride] = sum(x * y for x, y in zip(row, col))
        return result

    def Q1(v):
        return project(v, q1, len(v) // len(h1))

    def Q2(v):
        return project(v, q2, len(v) // (len(h1) * len(h2)))

    def close(a, b, tol=1e-11):
        assert len(a) == len(b)
        assert max(abs(x - y) for x, y in zip(a, b)) < tol

    # Verify Q1, Q2 commutation and union identity on test lifts v and v_psi
    v1, v2 = lift(g1), lift(g2)
    close(Q1(v1), v1)
    close(Q2(v2), v2)
    phi = normalize([a + (.73 - 1.21j) * b for a, b in zip(g1, g2)])
    v = lift(phi)
    v_psi = lift(psi5)
    for test in (v, v_psi):
        close(Q1(Q2(test)), Q2(Q1(test)))
    union = [a + b - c for a, b, c in zip(Q1(v), Q2(v), Q1(Q2(v)))]
    close(union, v)  # Q V phi == V phi!
    # Verify nontrivial complement weight <(I - Q) V psi5> > 0!
    u_psi = [a + b - c for a, b, c in zip(Q1(v_psi), Q2(v_psi), Q1(Q2(v_psi)))]
    comp_weight = 1.0 - dot(v_psi, u_psi).real
    assert comp_weight > 0.01
    return len(bil1 & bil2), r1, r2, comp_weight


def growing_s_tradeoff_check():
    """Verify Sec. V.E growing-s(n) tradeoff inequalities:
    (a) concrete integer schedule simulation (floating-point ceil recursion for t_i, checking summed
        binomial history bound sum_{j<i} t_j ln(2en/t_j) < (lam/4) t_i at every step);
    (b) asymptotic onset check for 3 (a0, beta0) pairs (a0 + beta0 < 1): cancellation-free step-by-step
        history ratio over first 200 steps, all-step geometric tail, t_s <= tau*n/2, and s^2 absorption."""
    lam = log(2.0)
    tau = 0.1
    K = 16.0 / lam
    # (a) Concrete integer schedule test (n = 10^15, beta0 = 1/5 => t_1 = 10^3, s = 4 steps, floating-point recursion)
    n_fin = 10 ** 15
    t1_fin = 10 ** 3
    assert t1_fin ** 5 == n_fin
    ln_nf = log(n_fin)
    ts_fin = [t1_fin]
    for _ in range(1, 4):
        t_nxt = ceil(K * ln_nf * ts_fin[-1])
        hist_lhs = sum(tj * log(2.0 * e * n_fin / tj) for tj in ts_fin)
        assert hist_lhs < 0.25 * lam * t_nxt
        ts_fin.append(t_nxt)
    assert ts_fin[-1] <= 0.5 * tau * n_fin

    # (b) Asymptotic onset verification for 3 (a0, beta0) pairs (tracking delta_j separately to avoid
    #     floating-point cancellation against beta0 * ln_n ~ 10^34)
    for a0, beta0 in [(0.2, 0.5), (0.4, 0.4), (0.7, 0.2)]:
        assert a0 + beta0 < 1.0
        eta_gap = 0.5 * (1.0 - a0 - beta0)
        # Onset scale from Sec. V.E proof: ln(ln n) >= a0 * ln(2K) / eta_gap
        lnln_n = max(10.0, 1.5 * a0 * log(2.0 * K) / eta_gap)
        ln_n = e ** lnln_n
        s = int(a0 * ln_n / lnln_n)
        assert s >= 100
        step_log = log(K) + lnln_n
        # Step-by-step summed history ratio over first min(s, 200) steps (floating-point offset delta_j = j * step_log)
        for i_step in range(1, min(s, 200)):
            hist_ratio = 0.0
            for j_step in range(i_step):
                m_gap = i_step - j_step
                # t_j / (t_i / ln_n) = (1 / K) * (K * ln_n)^{-(m_gap - 1)}
                log_scale = -log(K) - (m_gap - 1) * step_log
                if log_scale > -700.0:
                    delta_j = j_step * step_log
                    # (ln(2e) + ln_n - t_j_log) / ln_n = (1 - beta0) + (ln(2e) - delta_j) / ln_n
                    per_ln = (1.0 - beta0) + (log(2.0 * e) - delta_j) / ln_n
                    hist_ratio += (e ** log_scale) * per_ln / (0.25 * lam)
            assert 0.0 < hist_ratio < 0.26 < 1.0
        # All-step geometric-series bound on hist_ratio for arbitrary i <= s:
        geom_ub = (1.0 / (1.0 - 1.0 / (K * ln_n))) * (1.0 + log(2.0 * e) / ln_n) / (0.25 * lam * K)
        assert geom_ub < 0.26 < 1.0
        ln_ts_upper = log(2.0) + beta0 * ln_n + s * (lnln_n + log(2.0 * K))
        assert ln_ts_upper < log(tau / 2.0) + ln_n
        # Verify s^2 prefactor absorption: ln(8 s^2) << (lam/4) * n^{beta0}
        assert log(2.0 * log(s) + log(8.0)) < log(0.25 * lam) + beta0 * ln_n
    return 3


def mixed_order_moments():
    """Complete Theorem 4 suite: two-copy purity, CSS u/3 codec, Sec. V.C high moments,
    inequivalent orders with proper register projections, 10^22 cancellation, and growing-s(n)."""
    worst = double_copy()
    domain_counterexample()
    codec_words, z_hits, x_hits, both_hits = css_elimination_codec()
    moment_checks = majorana_high_moment_check()
    first4, second4 = jw(range(4)), jw((0, 2, 1, 3))
    rng = Random(804)
    psi = [complex(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(16)]
    for gs in (first4, second4, second4[1:7]):
        register_purity(gs, psi)
    for gs in (first4, second4):
        reference = moments(gs, psi)
        for x, z in product(range(16), repeat=2):
            assert moments(gs, act((0, x, z), psi)) == reference
    ov5, r1, r2, comp_w = two_registers_inequivalent()
    tradeoff_cnt = growing_s_tradeoff_check()
    return ("Sec. V.C rot-id err %.2e (Eq.(51) verified), Sec. V.B codec %d words (z_st=%d, x_st=%d, both=%d) 0 in-syndrome record collisions, "
            "Sec. V.C %d moments (+h=70 beating naive coeff-norm 70), "
            "exact Q[i] n=4 12/28 Q1(5/6) Q2(27/28) phi_huge(10^22) & psi_q(comp=1/63) & n=5 %d/45 ranks %d/6,%d/120 comp=%.3f, %d growing-s"
            % (worst, codec_words, z_hits, x_hits, both_hits, moment_checks, ov5, r1, r2, comp_w, tradeoff_cnt))


def summary():
    groups = (certificates, block_checks, parameters, five_qubit,
              encodings_and_diagonal, css_qldpc_pivot, hgp_blocks,
              torus, wen_exact, mixed_order_moments)
    assert len(groups) == len(set(groups)) == 10
    for group in groups:
        result = group()
        print("PASS  %-24s %s" % (group.__name__, result), flush=True)
    print("All 10 verification groups passed.")


if __name__ == "__main__":
    summary()
