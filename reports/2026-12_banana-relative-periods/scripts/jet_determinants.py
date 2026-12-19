"""Exact symbolic verification of:
  1. All-loop inhomogeneous causal Picard-Fuchs equations H_L I_L = -(L+1)! t^{m_L-1},
     Z_0-cancellation, polynomiality of Q_L in Q[t] (deg <= L-1), and Laurent regularity
     of c_j^{(L)} in Q[t, t^{-1}] for L = 2..6, plus leading UV pole
     [eps^{-L}] Delta_{L+1} = (-1)^{L+1}(L+1)/2 for L = 2..5.
  2. Explicit two-loop closed-form formulas (h_2, H_2, D_2, Q_2, P_2, G_2, E_2, det T_2).
  3. Reverse Bessel-IBP differential operator G_L and explicit left inverse E_L = (1/n!) Z_L o m_t
     for L = 2..6: U(1) = 0, S_n(1) = 0, ord(G_L) = L, [theta^L] G_L = h_L^{(L)}(t),
     exact Abel-Wronskian identity h_{L-1} - g_{L-1} = L(n/2 - m_L) h_L + L theta(h_L),
     Laurent coefficients in Q[t, t^{-1}], and exact right Ore divisibilities
     G_L D_L == 0 (mod H_L), E_L D_L == 1 (mod H_L), and D_L E_L == 1 (mod G_L).
  4. Exact global closed-form four-dimensional jet determinants
     det T_L(t) = ((-1)^{L(L-1)/2} / prod_{j=1}^L j!(j+1)!) * t^{L(n/2 - m_L)} (h_L^{(L)}(t))^L
     for L = 2, 3, 4, 5, 6 (and ordinary-derivative cross-check against Vanhove's
     coefficients for L = 3, 4).
  5. Explicit four-loop recursive sequence (one good prime p = 7 plus denominator prime)
     p_1 = 11, p_{j+1} = min{p prime: p > 27 p_j + 7}, t_j = 27 + 7/p_j (Theorem B, j = 1..6,
     starting at t_1 = 304/11), together with the two-prime subfamily t'_j = 27 + 133/p'_j
     (starting at t'_1 = 430/11).

Uses only exact rational-function and integer operations from picard_fuchs.py and dim_shift_4d.py.
"""
from pathlib import Path
import runpy
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import sympy as sp
from picard_fuchs import pf, H, t
from dim_shift_4d import derive_J_n, derive_Delta_n, eps, z2


def closed_form_det(L: int) -> sp.Expr:
    """Exact closed-form jet determinant of Theorem C(ii)."""
    n = L + 1
    m_L = (n + 1) // 2
    h_L = sp.Integer(1)
    for k in range(m_L):
        h_L *= (t - (n - 2 * k) ** 2)
    denom = sp.Integer(1)
    for j in range(1, L + 1):
        denom *= sp.factorial(j) * sp.factorial(j + 1)
    sign = (-1) ** (L * (L - 1) // 2)
    exp_t = sp.Rational(L * n, 2) - L * m_L
    assert exp_t.is_integer
    return sign * (t ** int(exp_t)) * (h_L ** L) / denom


EXPECTED_DET = {L: closed_form_det(L) for L in (2, 3, 4, 5, 6)}


# ---------------------------------------------------------------------------
# Ore algebra helpers in Q(t)<theta>, where theta = t d/dt, represented as
# lists [c_0(t), c_1(t), ..., c_d(t)] for sum_{j=0}^d c_j(t) theta^j.
# ---------------------------------------------------------------------------

def _trim(op: list[sp.Expr]) -> list[sp.Expr]:
    res = [sp.cancel(c) for c in op]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def ore_add(a: list[sp.Expr], b: list[sp.Expr], sign: int = 1) -> list[sp.Expr]:
    n = max(len(a), len(b))
    out = [
        sp.cancel((a[i] if i < len(a) else sp.Integer(0)) + sign * (b[i] if i < len(b) else sp.Integer(0)))
        for i in range(n)
    ]
    return _trim(out)


def ore_left_mul_theta(op: list[sp.Expr]) -> list[sp.Expr]:
    """Compute theta * op using theta * c(t) = c(t) theta + t c'(t)."""
    d = len(op) - 1
    out = [sp.Integer(0)] * (d + 2)
    for j, c in enumerate(op):
        if c != 0:
            out[j] += t * sp.diff(c, t)
            out[j + 1] += c
    return _trim(out)


def ore_left_mul_scalar(f: sp.Expr, op: list[sp.Expr]) -> list[sp.Expr]:
    return _trim([sp.cancel(f * c) for c in op])


def ore_mul(a: list[sp.Expr], b: list[sp.Expr]) -> list[sp.Expr]:
    """Multiply two Ore operators a * b in Q(t)<theta>."""
    pow_b = [b]
    for _ in range(len(a) - 1):
        pow_b.append(ore_left_mul_theta(pow_b[-1]))
    res = [sp.Integer(0)]
    for k, ck in enumerate(a):
        if ck != 0:
            res = ore_add(res, ore_left_mul_scalar(ck, pow_b[k]))
    return _trim(res)


def ore_comp_mt(op: list[sp.Expr]) -> list[sp.Expr]:
    """Compute op o m_t using theta^j (t f) = t (theta + 1)^j f."""
    d = len(op) - 1
    out = [sp.Integer(0)] * (d + 1)
    for j, c in enumerate(op):
        if c != 0:
            for k in range(j + 1):
                out[k] += t * c * sp.binomial(j, k)
    return _trim(out)


def ore_right_rem(a: list[sp.Expr], b: list[sp.Expr]) -> list[sp.Expr]:
    """Right Euclidean remainder of a divided by b in Q(t)<theta> (a = q*b + r, ord r < ord b)."""
    r = _trim(a)
    b = _trim(b)
    db = len(b) - 1
    lb = b[db]
    assert lb != 0
    while len(r) - 1 >= db and not (len(r) == 1 and r[0] == 0):
        dr = len(r) - 1
        k = dr - db
        q_coeff = sp.cancel(r[dr] / lb)
        term = b
        for _ in range(k):
            term = ore_left_mul_theta(term)
        term = ore_left_mul_scalar(q_coeff, term)
        r = ore_add(r, term, sign=-1)
    return r


def is_laurent_poly_t(expr: sp.Expr) -> bool:
    """Return True iff expr lies in Q[t, t^{-1}] (explicitly asserting QQ coefficient domain)."""
    c = sp.cancel(expr)
    if not (c.free_symbols <= {t}):
        return False
    num, den = sp.fraction(c)
    try:
        num_poly = sp.Poly(sp.expand(num), t, domain=sp.QQ)
        den_poly = sp.Poly(sp.expand(den), t, domain=sp.QQ)
    except sp.CoercionFailed:
        return False
    assert num_poly.domain == sp.QQ and den_poly.domain == sp.QQ
    # A polynomial in Q[t] is a nonzero monomial c*t^k iff it has exactly one nonzero term.
    return len(den_poly.terms()) == 1


def is_poly_t(expr: sp.Expr, max_deg: int) -> bool:
    """Return True iff expr lies in Q[t] of degree <= max_deg (explicitly asserting QQ domain)."""
    c = sp.cancel(expr)
    if not (c.free_symbols <= {t}):
        return False
    num, den = sp.fraction(c)
    if den.has(t):
        return False
    try:
        num_poly = sp.Poly(sp.expand(num), t, domain=sp.QQ)
        den_poly = sp.Poly(sp.expand(den), t, domain=sp.QQ)
    except sp.CoercionFailed:
        return False
    assert num_poly.domain == sp.QQ and den_poly.domain == sp.QQ
    return den_poly.degree() == 0 and num_poly.degree() <= max_deg


def build_H_L(L: int) -> list[sp.Expr]:
    """Return coefficient vector [h_0, ..., h_L] of H_L = t^{m_L-1} L_L o m_t in Q[t]<theta>."""
    terms = pf(L)
    m = len(terms) - 1
    assert m == (L + 2) // 2
    p = sp.Poly(sum(t ** (m - k) * v.subs(H, -1 - H) for k, v in enumerate(terms)), H)
    assert p.degree() == L
    sign = (-1) ** L
    h_vec = [sp.expand(sign * p.nth(j)) for j in range(L + 1)]
    n = L + 1
    expected_lead = sp.Integer(1)
    for k in range((n + 1) // 2):
        expected_lead *= (t - (n - 2 * k) ** 2)
    assert sp.expand(h_vec[L] - expected_lead) == 0
    return h_vec


def build_reverse_G_L_and_E_L(L: int) -> tuple[list[sp.Expr], list[sp.Expr]]:
    """Construct the reverse Bessel-IBP operator G_L = t^{m_L-1} V o m_t and
    explicit left inverse E_L = (1/n!) Z_L o m_t of Theorem C(ii)."""
    n = L + 1
    m_L = (n + 1) // 2
    S: list[list[sp.Expr]] = [[sp.Integer(1)], [sp.Integer(1 - n), sp.Integer(1)]]
    for j in range(1, n):
        t1 = ore_add(ore_left_mul_theta(S[j]), ore_left_mul_scalar(sp.Integer(1 - n + j), S[j]))
        th2_prev = ore_left_mul_theta(ore_left_mul_theta(S[j - 1]))
        t2 = ore_left_mul_scalar(sp.Integer(j * (n - j + 1)) / t, th2_prev)
        S.append(ore_add(t1, t2, sign=-1))
    # Explicit left inverse from S_n(1) = 0 => S_n = Z_L o theta
    assert sp.cancel(S[n][0]) == 0, f"S_{n}(1) != 0 at L={L}: {S[n][0]}"
    Z_L = S[n][1:]
    E_L = ore_left_mul_scalar(sp.Rational(1, sp.factorial(n)), ore_comp_mt(Z_L))
    # Reverse operator from U = S_n - n t^{-1} theta S_{n-1} = V o theta
    U = ore_add(S[n], ore_left_mul_scalar(sp.Integer(n) / t, ore_left_mul_theta(S[n - 1])), sign=-1)
    assert sp.cancel(U[0]) == 0, f"U(1) != 0 at L={L}: {U[0]}"
    V = U[1:]
    assert len(V) - 1 == L
    G_L = ore_left_mul_scalar(t ** (m_L - 1), ore_comp_mt(V))
    assert len(G_L) - 1 == L
    return G_L, E_L


def build_reverse_G_L(L: int) -> list[sp.Expr]:
    return build_reverse_G_L_and_E_L(L)[0]


def verify_all_loop_theorem_C(L: int, check_delta: bool = True, check_det: bool = True):
    """Verify Theorem C (Steps 1-4, Abel-Wronskian identity, E_L, and closed-form det T_L)."""
    n = L + 1
    m_L = (n + 1) // 2
    h_vec = build_H_L(L)
    coeff, Q_L, pf_inhom = derive_J_n(n)

    # 1. Exact inhomogeneous equation: H_L I_L = -n! t^{m_L - 1}
    I_syms = [sp.Symbol(f"I_d{j}") for j in range(L + 1)]
    ratio = sp.cancel(h_vec[L] / pf_inhom.coeff(I_syms[L]))
    scaled_pf = sp.expand(ratio * pf_inhom)
    for j in range(L + 1):
        assert sp.simplify(scaled_pf.coeff(I_syms[j]) - h_vec[j]) == 0
    const_term = sp.simplify(scaled_pf - sum(h_vec[j] * I_syms[j] for j in range(L + 1)))
    rhs = sp.simplify(-const_term)
    expected_rhs = -sp.factorial(n) * t ** (m_L - 1)
    assert sp.simplify(rhs - expected_rhs) == 0

    # 2. Laurent regularity of c_j^{(L)} in Q[t, t^{-1}] and polynomiality of Q_L in Q[t] (deg <= L - 1)
    assert len(coeff) == L
    for c in coeff:
        assert is_laurent_poly_t(c), f"Non-Laurent shift coefficient at L={L}: {c}"
    assert is_poly_t(Q_L, L - 1), f"Q_{L} not polynomial of degree <= {L-1}: {Q_L}"

    # 3. Reverse Bessel-IBP operator G_L and explicit left inverse E_L
    G_L, E_L = build_reverse_G_L_and_E_L(L)
    assert sp.expand(G_L[L] - h_vec[L]) == 0, f"Leading coeff mismatch at L={L}"
    for c in G_L:
        assert is_laurent_poly_t(c), f"Non-Laurent G_{L} coefficient: {c}"
    for c in E_L:
        assert is_laurent_poly_t(c), f"Non-Laurent E_{L} coefficient: {c}"

    # Abel-Wronskian identity: h_{L-1} - g_{L-1} = L(n/2 - m_L) h_L + L * t * d/dt(h_L)
    aw_lhs = sp.expand(h_vec[L - 1] - G_L[L - 1])
    aw_rhs = sp.expand((sp.Rational(L * n, 2) - L * m_L) * h_vec[L] + L * t * sp.diff(h_vec[L], t))
    assert sp.simplify(aw_lhs - aw_rhs) == 0, f"Abel-Wronskian mismatch at L={L}"

    # Right Ore divisibilities: G_L D_L == 0 (mod H_L), E_L D_L == 1 (mod H_L), D_L E_L == 1 (mod G_L)
    rem_GD = ore_right_rem(ore_mul(G_L, coeff), h_vec)
    assert len(rem_GD) == 1 and rem_GD[0] == 0, f"G_{L} D_{L} != 0 mod H_{L}: remainder={rem_GD}"
    rem_ED = ore_right_rem(ore_add(ore_mul(E_L, coeff), [sp.Integer(1)], sign=-1), h_vec)
    assert len(rem_ED) == 1 and rem_ED[0] == 0, f"E_{L} D_{L} != 1 mod H_{L}: remainder={rem_ED}"
    rem_DE = ore_right_rem(ore_add(ore_mul(coeff, E_L), [sp.Integer(1)], sign=-1), G_L)
    assert len(rem_DE) == 1 and rem_DE[0] == 0, f"D_{L} E_{L} != 1 mod G_{L}: remainder={rem_DE}"

    # 4. Leading UV pole and local polynomial P_L from Delta_{L+1}
    delta_msg = ""
    if check_delta:
        Delta_n = derive_Delta_n(n)
        expected_lead_pole = sp.Rational(((-1) ** n) * n, 2)
        got_lead_pole = sp.simplify(Delta_n.coeff(eps, -L))
        assert got_lead_pole == expected_lead_pole, f"Lead pole mismatch at L={L}: {got_lead_pole}"
        assert sp.simplify(sp.series(eps ** L * Delta_n, eps, 0, 1).removeO() - expected_lead_pole) == 0
        P_L = sp.expand(Q_L + Delta_n.coeff(eps, 0))
        assert sp.Poly(P_L, t).degree() <= L - 1
        delta_msg = f", [eps^-{L}]Delta={got_lead_pole}"

    print(
        f"L = {L}  inhom RHS = {rhs}, Q_{L} in Q[t] (deg<={L-1}), Abel-Wronskian=0, "
        f"G_{L}D_{L}=0 (mod H_{L}), E_{L}D_{L}=1 (mod H_{L}), D_{L}E_{L}=1 (mod G_{L}){delta_msg}  [PASS]"
    )

    # 5. Explicit two-loop checks (Corollary 7.5(i))
    if L == 2:
        h2 = (t - 1) * (t - 9)
        assert [sp.expand(x) for x in h_vec] == [sp.expand(t * (t - 3)), sp.expand(2 * t * (t - 5)), sp.expand(h2)]
        assert sp.cancel(coeff[0] - h2 / 12) == 0
        assert sp.cancel(coeff[1] - h2 * (t + 3) / (12 * t)) == 0
        assert sp.expand(Q_L - (sp.Rational(5, 4) * t - sp.Rational(3, 2))) == 0
        assert sp.expand(P_L - (sp.Rational(13, 8) * t - 9 - sp.Rational(3, 2) * z2)) == 0
        assert [sp.expand(x) for x in G_L] == [sp.expand(4 * t), sp.expand(9 - t ** 2), sp.expand(h2)]
        # Explicit E_2 = (1/6) Z_2 o m_t = ((t-7)/6)*theta^2 - ((t+3)/6)*theta + 2/3
        expected_E2 = [sp.Rational(2, 3), -(t + 3) / 6, (t - 7) / 6]
        assert all(sp.cancel(E_L[i] - expected_E2[i]) == 0 for i in range(3))
        # Explicit L=2 on-shell values at t=1 (physical branch analytic at t=1<9; H_2 I_2 = -6t gives I_2(1)+4 I_2'(1)=3)
        F2_at_1 = sp.expand(P_L.subs(t, 1))
        assert F2_at_1 == -sp.Rational(59, 8) - sp.Rational(3, 2) * z2
        # Differentiating F_2(t) = ((t-1)(t-9)/12)*(I_2 + (t+3) I_2') + P_2 at t=1 gives P_2'(1) - (8/12)*(I_2(1)+4 I_2'(1))
        F2_prime_at_1 = sp.diff(P_L, t).subs(t, 1) - sp.Rational(8, 12) * 3
        assert F2_prime_at_1 == -sp.Rational(3, 8)
        print("L = 2  explicit H_2, D_2, Q_2, P_2, G_2, E_2 & on-shell F_2(1), F_2'(1) match  [PASS]")

    # 6. Exact closed-form jet determinant det T_L(t) for L = 2..6
    if check_det and L in EXPECTED_DET:
        rel = [-h_vec[j] / h_vec[L] for j in range(L)]
        rows = [[sp.cancel(coeff[j]) for j in range(L)]]
        for _ in range(L - 1):
            a = rows[-1]
            rows.append([
                sp.cancel(t * a[j].diff(t) + (a[j - 1] if j else 0) + a[-1] * rel[j])
                for j in range(L)
            ])
        det = sp.factor(sp.Matrix(rows).det(method="domain-ge"))
        assert sp.cancel(det - EXPECTED_DET[L]) == 0
        print(f"L = {L}  det T_{L}(t) = {det}")
        if L in (3, 4):
            print(f"L = {L}  det T_{L}(27) = {det.subs(t, 27)}")


def verify_ordinary_route(L: int):
    """Cross-check using ordinary derivatives and transcribed Vanhove coefficients."""
    source = ROOT / "independent" / "physics" / "compare_prior.py"
    args = runpy.run_path(str(source))
    D = args["prior"][L][0]
    p = {
        3: [4 - t, -7 * t ** 2 + 68 * t - 64, -6 * t * (t ** 2 - 15 * t + 32), -t ** 2 * (t - 16) * (t - 4)],
        4: [t - 5, (3 * t - 5) * (5 * t - 57), 25 * t ** 3 - 518 * t ** 2 + 1839 * t - 450,
            2 * t * (5 * t ** 3 - 140 * t ** 2 + 777 * t - 450), t ** 2 * (t - 25) * (t - 9) * (t - 1)],
    }[L]
    R = sp.zeros(L)
    for i in range(L - 1):
        R[i, i + 1] = 1
    for i in range(L):
        R[-1, i] = -p[i] / p[-1]
    M = sp.Matrix([D])
    for _ in range(1, L):
        M = M.col_join((M[-1, :].diff(t) + M[-1, :] * R).applyfunc(sp.cancel))
    value = sp.cancel(M.det(method="bareiss"))
    assert sp.cancel(value - EXPECTED_DET[L]) == 0
    print(f"L = {L}  ordinary-derivative det agrees: det(27) = {value.subs(t, 27)}")


def verify_explicit_4loop_sequences(count: int = 6):
    """Verify arithmetic conditions for:
      (a) Single-prime 4-loop sequence (Theorem B):
          p_1 = 11, p_{j+1} = min{p prime: p > 27 p_j + 7}, t_j = 27 + 7/p_j (t_1 = 304/11).
      (b) Two-prime 4-loop subfamily:
          p'_1 = 11, p'_{j+1} = min{p prime: p > 27 p'_j + 133}, t'_j = 27 + 133/p'_j (t'_1 = 430/11).
    """
    for label, mod_num, expected_prefix, check_19 in [
        ("Single-prime 4-loop sequence (Theorem B)", 7, [11, 307, 8297, 224027, 6048743, 163316089], False),
        ("Two-prime 4-loop subfamily (mod 133)", 133, [11, 431, 11777, 318127, 8589563, 231918353], True),
    ]:
        primes = [11]
        while len(primes) < count:
            primes.append(int(sp.nextprime(27 * primes[-1] + mod_num)))
        assert primes[: len(expected_prefix)] == expected_prefix
        ts = [sp.Rational(27 * p + mod_num, p) for p in primes]
        for j, (pj, tj) in enumerate(zip(primes, ts), start=1):
            assert pj > 5 and sp.igcd(pj, mod_num) == 1
            assert tj > 25
            num, den = tj.p, tj.q
            assert (num - 27 * den) % 7 == 0 and den % 7 != 0
            if check_19:
                assert (num - 27 * den) % 19 == 0 and den % 19 != 0
            assert den == pj and num % pj != 0
            for pi, ti in zip(primes[: j - 1], ts[: j - 1]):
                assert pi % pj != 0
                ti_mod = (ti.p * pow(ti.q, -1, pj)) % pj
                assert ti_mod not in (0, 1, 9, 25), f"Bad reduction at j={j}: t_i mod {pj} = {ti_mod}"
        print(f"\n{label} (j=1..{count}): p = {primes}  [ALL CONDITIONS PASS]")
        print(f"  First point t_1 = {ts[0]}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization to preserve assertions.")
    for L in (2, 3, 4, 5, 6):
        verify_all_loop_theorem_C(L, check_delta=(L <= 5), check_det=True)
        if L in (3, 4):
            verify_ordinary_route(L)
    verify_explicit_4loop_sequences(6)
    print("\nALL THEOREM B & THEOREM C SYMBOLIC CHECKS PASSED!")
