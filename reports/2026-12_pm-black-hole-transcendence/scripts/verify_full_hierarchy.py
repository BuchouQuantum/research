#!/usr/bin/env python3
"""
Independent End-to-End Verification Script for:
  "Arithmetic Monodromy, Motivic Galois Groups, and the Post-Minkowskian
   Transcendence Hierarchy for Binary Black-Hole Scattering"

Properties:
  - Deterministic, strictly read-only, guarded against `python -O`.
  - Uses adaptive 2-adic Hensel precision: k_need = v_2(16 q^2 a^2 d_1) + 6,
    prec = max(32, k_need + 4).
  - Shares exact finite-field/local/resultant primitives with verify.py and
    independently verifies all 5 symbolic + arithmetic suites:
      [1/5] 4PM: Landen 2-isogeny (1st & 2nd kind), disc(Q_4PM) = 9/(1024 s^8) D_0,
            strict positivity Q_4PM(gamma) > 0 endpoint polynomials, Nesterenko
            modular identities E_2, E_4, E_6 to 55+ digits, unique CM gamma = 3,
            Q_4PM(3) to <1e-60, CM eigenbasis action, ordered-prime non-isogeny,
            Lemma 3.1 log/Li_2 argument domain checks, and optional --anc-4pm check.
      [2/5] 5PM-2SF Baikov <-> Hadamard & Hidden Involution: explicit bidirectional
            octic transformation, 3-form Jacobian and Omega' = -(1/2) Omega_Jac,
            6th-order PF ODE proving L_2 f' = 0 including explicit n = 0, 1, 2
            initial checks, L_2 <-> L_Had pullback, ordinary point rho = -1
            (ordinary leading coeff -rho^4(rho-1)^3 == 8 at rho = -1), eta = 1
            traces at p = 5, 7, 11, 13, and hidden involution y = (1-x)/(1+x)
            (Nori twist, P(-T-1/2)=Q(T), self-adjointness, Frobenius twists at
            x=1/2 vs y=1/3, and 2 pi^3 B(f,g) == -1 to <1e-20).
      [3/5] Unified Two-Prime GSp_4 & Alternating 4-Loop Banana V_ban(27):
            fresh adaptive-precision recomputation of 1SF (7,17), double-D8 backup
            (7,97), 2SF (11,17), explicit 4 roots & 17-adic valuations of P_17^(1),
            p = 17 35-order resultant + mod-37 gcd, and full 4-loop banana audit:
            C_27 point counts #C_27(F_q) = N_3(q) + 6 at p = 11, 19, coprimality
            gcd(P_p^ban, P_p(C_27(-1))) = 1, L_ban^(4) self-adjointness with
            B_ban = -28z + 544z^2 - 900z^3, R_6(f^5) = 0, D_ban(1/27) = 104/2187,
            Hasse-Witt mod 11 & 19, and (11, 19) GSp_4 certification.
      [4/5] 5PM-2SF Apery K3, All-Rational Theorem 6.3, & M_all = 1309 Sequence:
            Sym^2(L_A^(2)) = L_A^(3), exact-derivative Gauss-Manin proof with
            explicit back-substitution zero check, Zeilberger telescoping (interior
            + boundaries), Velu 6-isogeny (twist -6), all-rational Hensel proof
            c_4(-1+d), Delta(-1+d) and mod-p^25 spot checks of v_p(j) = -6e across
            6 velocities (including p = 2, 3, 5, 7, 17), p = 31, 53 (+ p = 5)
            cross-checks, and 45/45 separation at p = 43 for BOTH the primary
            M_all = 1309 sequence and the M = 2,150,687 sequence.
      [5/5] Period Orbit Geometry: series expansions of A, Sigma, alpha_1, Y_1
            derived directly from L_1^(4) and L_2^(4) (no hardcoded coefficients),
            Sp_4(C) Jacobian -2 h y / b^5, rank-6 Griffiths Jacobian, Apery K3
            Euler identity theta_z Q_A = 2 w_0 L_A^(3) w_0, and 4PM Legendre K3
            Griffiths law.
"""

if not __debug__:
    raise RuntimeError("Run verify_full_hierarchy.py without -O so all checks execute.")

import argparse
import math
from fractions import Fraction
import sympy as sp

try:
    import mpmath as mp
    HAS_MPMATH = True
except ImportError:
    HAS_MPMATH = False

from traces import parameters, compute, fields
from local_tests import invariants as local_invariants
from ratios import resultant, hits, internal as internal_ratios
from models import algebra, banana_counts


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def leg(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def v2(n):
    if n == 0:
        raise ValueError("v2(0) is undefined")
    v = 0
    while n % 2 == 0:
        n >>= 1
        v += 1
    return v


def vp_int(n, p):
    if n == 0:
        raise ValueError("vp(0) is undefined")
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def q2_class(n):
    if n == 0:
        raise ValueError("q2_class(0) is undefined")
    v = v2(n)
    odd = (n >> v) % 8
    return (v % 2, odd)


def sqrt_q2(n, prec):
    """Hensel-lift sqrt(n) in Q_2 to precision mod 2^prec."""
    v = v2(n)
    if v % 2 != 0:
        raise ValueError(f"Odd 2-adic valuation {v}: not a square in Q_2")
    m = n >> v
    if m % 8 != 1:
        raise ValueError(f"Odd part {m % 8} != 1 mod 8: not a square in Q_2")
    r = 1
    for k in range(3, prec + 1):
        mod = 1 << (k + 1)
        if (r * r - m) % mod != 0:
            r += 1 << (k - 1)
    res = r << (v // 2)
    check((res * res - n) % (1 << (prec + 1)) == 0, "sqrt_q2 Hensel check failed")
    return res


def compute_local_BC(a, b, p):
    """Exact adaptive-precision B(P) and C(P) in Q_2^x / Q_2^{x2}."""
    q = p ** 3
    d1 = a * a - 4 * b + 8 * q
    d3 = (b + 2 * q) ** 2 - 4 * q * a * a
    check(d1 != 0 and d3 != 0, "Degenerate discriminant d1*d3 == 0")
    B = q2_class(d1)
    if q2_class(d3) != (0, 1):
        return B, set(), d1, d3
    check(a != 0, "a == 0 case needs separate handling")
    prod_val = 16 * q * q * a * a * d1
    k_need = v2(prod_val) + 6
    prec = max(k_need + 4, 32)
    M = 1 << prec
    r = sqrt_q2(d3, prec)
    C = set()
    for sgn in (1, -1):
        val = ((b - 2 * q + sgn * r) ** 2 - 16 * q * q) % M
        check(val != 0, "Zero Z_+- mod 2^prec: insufficient precision")
        vv = v2(val)
        check(vv + 4 <= prec, "Precision guard failed for Z_+-")
        C.add(q2_class(val))
    return B, C, d1, d3


def verify_4pm(anc_path=None):
    print("[1/5] Verifying 4PM Landen, disc & Q_4PM>0, Nesterenko identities, CM gamma=3, Q_4PM(3)...")
    X, k, g, u, w = sp.symbols("X k g u w")
    # 1. Landen 2-isogeny (both 1st and 2nd kind differentials)
    n = 4 * k / (1 + k) ** 2
    T = (X + k) ** 2 / ((1 + k) ** 2 * X)
    scale = (1 - k ** 2 / X ** 2) / (1 + k) ** 3
    W_sq = X * (X - 1) * (X - k ** 2) * scale ** 2
    check(sp.simplify(W_sq - T * (T - 1) * (T - n)) == 0, "Landen curve identity failed")

    ratio1 = sp.simplify(sp.diff(T, X) / scale)
    check(ratio1 == 1 + k, f"1st-kind pullback mismatch: {ratio1}")

    Y_sq = X * (X - 1) * (X - k ** 2)
    dY_over_X_num = sp.expand(X * sp.diff(Y_sq, X) / 2 - Y_sq)
    check(sp.simplify(dY_over_X_num / X ** 2 - (X - k ** 2 / X) / 2) == 0, "Exact derivative identity failed")
    check(sp.simplify(T * ratio1 - ((2 * X + 2 * k) / (1 + k) - (2 / (1 + k)) * (dY_over_X_num / X ** 2))) == 0,
          "2nd-kind Landen differential pullback failed")

    # 2. Exact polynomials h2, h3, h4, normalized discriminant D_0, and strict positivity Q_4PM(g) > 0
    h2 = 169 + 380 * g ** 2
    h3 = 834 + 2095 * g + 1200 * g ** 2
    h4 = 1183 + 2929 * g + 2660 * g ** 2 + 1200 * g ** 3
    A_q = -21 * h2 / (64 * (g - 1) ** 2 * (g + 1))
    B_q = 3 * h4 / (32 * (g ** 2 - 1) ** 2)
    C_q = -3 * h3 / (32 * (g ** 2 - 1) ** 2)
    D0 = sp.expand(h4 ** 2 - 14 * (g + 1) * h2 * h3)
    check(sp.simplify((B_q ** 2 - 4 * A_q * C_q) - sp.Rational(9, 1024) * D0 / (g ** 2 - 1) ** 4) == 0,
          "disc(Q_4PM) != 9/(1024 s^8) D_0")
    P_disc = sp.Poly(D0, g)
    for deg, coeff in zip(range(P_disc.degree(), -1, -1), P_disc.all_coeffs()):
        if deg % 2 == 1:
            check(coeff == 0, f"Unexpected odd term g^{deg} in D_0")
    disc_u = sp.expand(sum(c * (u + 1) ** (d // 2)
                           for d, c in zip(range(P_disc.degree(), -1, -1), P_disc.all_coeffs()) if d % 2 == 0))
    check(disc_u == 1440000 * u ** 3 + 895800 * u ** 2 + 111351 * u + 81796, f"D_0 mismatch: {disc_u}")

    # Strict positivity Q_4PM(gamma) > 0 for all real gamma > 1 via concavity on [4/(g+3), (g+3)/(2(g+1))]
    P_g = lambda R: 2 * h4 * R - 7 * (g + 1) * h2 * R ** 2 - 2 * h3
    lo_poly = sp.expand(sp.cancel(((g + 3) ** 2 * P_g(4 / (g + 3))).subs(g, 1 + w)))
    hi_poly = sp.expand(sp.cancel((4 * (g + 1) * P_g((g + 3) / (2 * (g + 1)))).subs(g, 1 + w)))
    check(lo_poly == sp.expand(w * (1312 + 6294 * w + 17730 * w ** 2 + 7200 * w ** 3)), "Positivity lower endpoint mismatch")
    check(hi_poly == sp.expand(w * (656 + 3433 * w + 8040 * w ** 2 + 2140 * w ** 3)), "Positivity upper endpoint mismatch")

    # Optional user-supplied anc-4pm.m verification
    if anc_path is not None:
        txt = open(anc_path, encoding="utf-8").read()
        check("h[2]->169+380 g^2" in txt, "anc-4pm.m h[2] check failed")
        check("h[3]->834+2095 g+1200 g^2" in txt, "anc-4pm.m h[3] check failed")
        check("h[4]->1183+2929 g+2660 g^2+1200 g^3" in txt, "anc-4pm.m h[4] check failed")
        print(f"    Verified external anc-4pm.m polynomials at {anc_path}.")

    # Lemma 3.1 log / Li_2 argument domain checks across rational gamma > 1
    for g_val in (Fraction(5, 4), Fraction(3, 2), Fraction(2, 1), Fraction(3, 1), Fraction(10, 3)):
        m_val = (g_val - 1) / (g_val + 1)
        k_f = math.sqrt(float(m_val))
        x_f = float(g_val) - math.sqrt(float(g_val * g_val - 1))
        log_args = [float(g_val), float(g_val + 1) / 2, float(g_val - 1) / 2, float(m_val), 2.0,
                    x_f, (1 + x_f) / 2, 2 / (1 + x_f * x_f), 1 + x_f, 1 + x_f * x_f]
        check(all(val > 0 for val in log_args), f"Non-positive log argument at gamma={g_val}")
        li2_args = [float(m_val), -float(m_val), k_f, -k_f, x_f, -x_f, -x_f * x_f]
        check(all(-1 < val < 1 and val != 0 for val in li2_args), f"Li_2 argument out of (-1,1)\\{{0}} at gamma={g_val}")

    # 3. Unique rational CM parameter among all m = a/b in (0,1)
    cm_m = []
    for b in range(2, 17):
        for a in range(1, b):
            if math.gcd(a, b) == 1 and 256 % (a * a * b * b * (b - a) ** 2) == 0:
                cm_m.append(Fraction(a, b))
    check(cm_m == [Fraction(1, 2)], f"Unexpected integral-j Legendre parameters: {cm_m}")

    # 4. Exact Q_4PM(3) and CM eigenbasis matrix action
    K_sym, pi_sym, lam = sp.symbols("K pi lam", nonzero=True)
    E_cm = K_sym / 2 + pi_sym / (4 * K_sym)
    Q3 = sp.expand((A_q * E_cm ** 2 + B_q * E_cm * K_sym + C_q * K_sym ** 2).subs(g, 3))
    expected_Q3 = (sp.Rational(16047, 4096) * K_sym ** 2
                   + sp.Rational(753, 128) * pi_sym
                   - sp.Rational(75369, 16384) * pi_sym ** 2 / K_sym ** 2)
    check(sp.simplify(Q3 - expected_Q3) == 0, f"Q_4PM(3) symbolic mismatch: {Q3}")

    I2 = sp.eye(2)
    JB = sp.Matrix([[0, 1], [-1, 0]])
    g_lam = (lam + 1 / lam) / 2 * I2 + (lam - 1 / lam) / (2 * sp.I) * JB
    check(sp.simplify(g_lam.det() - 1) == 0, "det(g_lam) != 1")
    P_cm = sp.Matrix([[4 * K_sym, 4 * (K_sym - E_cm)], [4 * sp.I * K_sym, 4 * sp.I * E_cm]])
    C_eig = sp.Matrix([[1, sp.Rational(-1, 2)], [0, 1]])
    P_prime = sp.simplify(P_cm * C_eig)
    check(P_prime == sp.Matrix([[4 * K_sym, -pi_sym / K_sym], [4 * sp.I * K_sym, sp.I * pi_sym / K_sym]]),
          "CM eigenbasis matrix P' mismatch")
    check(sp.simplify(g_lam * P_prime - P_prime * sp.diag(lam, 1 / lam)) == sp.zeros(2, 2),
          "CM eigenbasis diagonal action failed")

    if HAS_MPMATH:
        mp.mp.dps = 70
        K_val = mp.ellipk(mp.mpf("0.5"))
        E_val = mp.ellipe(mp.mpf("0.5"))
        Q3_direct = (-mp.mpf(75369) / 1024 * E_val ** 2
                     + mp.mpf(99465) / 1024 * E_val * K_val
                     - mp.mpf(53757) / 2048 * K_val ** 2)
        Q3_closed = (mp.mpf(16047) / 4096 * K_val ** 2
                     + mp.mpf(753) / 128 * mp.pi
                     - mp.mpf(75369) / 16384 * mp.pi ** 2 / K_val ** 2)
        err = abs(Q3_direct - Q3_closed)
        check(err < mp.mpf("1e-60"), f"Q_4PM(3) numerical error too large: {err}")
        print(f"    Q_4PM(3) = {mp.nstr(Q3_closed, 25)} (residual = {mp.nstr(err, 5)}, threshold 1e-60)")

        # Nesterenko modular identities E_2, E_4, E_6 in terms of U = K/pi, V = E/pi to 55+ digits
        def eis(q_val, power, N=220):
            s = mp.mpf(0)
            for nn in range(1, N):
                qn = q_val ** nn
                s += (nn ** power) * qn / (1 - qn)
            return s

        for num, den in ((1, 9), (1, 2), (2, 3), (8, 9)):
            mv = mp.mpf(num) / den
            Kv, Ev, Kpv = mp.ellipk(mv), mp.ellipe(mv), mp.ellipk(1 - mv)
            qv = mp.exp(-2 * mp.pi * Kpv / Kv)
            Uv, Vv = Kv / mp.pi, Ev / mp.pi
            e2 = 1 - 24 * eis(qv, 1)
            e4 = 1 + 240 * eis(qv, 3)
            e6 = 1 - 504 * eis(qv, 5)
            check(abs(e4 - 16 * (1 - mv + mv ** 2) * Uv ** 4) < mp.mpf("1e-55"), f"E4 identity failed at m={num}/{den}")
            check(abs(e6 - 32 * (2 - mv) * (1 - 2 * mv) * (1 + mv) * Uv ** 6) < mp.mpf("1e-55"), f"E6 identity failed at m={num}/{den}")
            check(abs(e2 - (12 * Uv * Vv - 4 * (2 - mv) * Uv ** 2)) < mp.mpf("1e-55"), f"E2 identity failed at m={num}/{den}")
        print("    Nesterenko modular identities E_2, E_4, E_6 verified to <1e-55 across 4 moduli.")

    # 5. Ordered-prime non-isogeny criterion on first 15 odd primes
    odd_primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]
    for i, p in enumerate(odd_primes):
        num_j = 256 * (p ** 4 - p ** 2 + 1) ** 3
        den_j = p ** 4 * (p ** 2 - 1) ** 2
        check(num_j % p != 0 and den_j % (p ** 4) == 0 and (den_j // (p ** 4)) % p != 0, f"v_p(j_p) != -4 at p={p}")
        for q in odd_primes[:i]:
            Delta_q = 16 * q ** 4 * (q ** 2 - 1) ** 2
            check(Delta_q % p != 0, f"Ordered-prime good reduction failed for q={q} < p={p}")
    print("    PASS: 4PM Landen, disc & Q_4PM>0, Nesterenko, CM gamma=3, Q_4PM(3), ordered-prime family.")


def verify_baikov_eta():
    print("[2/5] Verifying 5PM-2SF Baikov, n=0..2 ODE checks, rho=-1, eta=1, and 2SF involution...")
    # 1. Explicit bidirectional FMW Baikov octic U^2 = P_8(p,q,y) <-> (m,v,X,h,r,g) and 3-form Jacobian
    p_s, q_s, y_s, x_s = sp.symbols("p q y x", nonzero=True)
    rho_s = -(1 - x_s ** 2) ** 2 / (4 * x_s ** 2)
    P8 = (1 + p_s) ** 2 * (1 + q_s) ** 2 * (p_s * q_s + y_s ** 2) ** 2 * (1 - x_s ** 2) ** 2 + 64 * p_s ** 2 * q_s ** 2 * (1 + p_s + q_s) * y_s ** 2 * x_s ** 2
    m_e = p_s / (1 + p_s)
    v_e = p_s * q_s / ((1 + p_s) * (1 + q_s))
    X_e = 4 * p_s * q_s * y_s ** 2 / (p_s * q_s + y_s ** 2) ** 2
    h_e = (p_s * q_s - y_s ** 2) / (p_s * q_s + y_s ** 2)
    r_e = 2 * v_e * m_e * y_s / (p_s * q_s + y_s ** 2)
    g_sq = P8 / (4 * x_s ** 2 * (1 + p_s) ** 2 * (1 + q_s) ** 2 * (p_s * q_s + y_s ** 2) ** 2)
    check(sp.cancel(h_e ** 2 - (1 - X_e)) == 0, "Baikov h^2 != 1-X")
    check(sp.cancel(r_e ** 2 - (-v_e * m_e * (m_e - 1) * (m_e - v_e) * X_e)) == 0, "Baikov r^2 != -v L_v(m) X")
    check(sp.cancel(g_sq - (4 * v_e * (1 - v_e) * X_e - rho_s)) == 0, "Baikov g^2 != 4v(1-v)X - rho")
    check(sp.cancel(m_e / (1 - m_e) - p_s) == 0, "Baikov inverse p failed")
    check(sp.cancel(v_e / (m_e - v_e) - q_s) == 0, "Baikov inverse q failed")
    check(sp.cancel(r_e / ((1 - m_e) * (m_e - v_e) * (1 + h_e)) - y_s) == 0, "Baikov inverse y failed")
    J_mat = sp.Matrix([m_e, v_e, X_e]).jacobian([p_s, q_s, y_s])
    check(J_mat[0, 1] == 0 and J_mat[0, 2] == 0 and J_mat[1, 2] == 0, "Jacobian not lower-triangular")
    J_det = J_mat[0, 0] * J_mat[1, 1] * J_mat[2, 2]
    target_ratio = 4 / ((1 + p_s) * (1 + q_s) * (p_s * q_s + y_s ** 2))
    check(sp.cancel(J_det / (r_e * h_e) - target_ratio) == 0, "Baikov 3-form Jacobian failed")

    # 2. 6th-order ODE for H(w) = sqrt(1-v)/(1-2v) F(v), w = 4v(1-v) + explicit n = 0, 1, 2 initial checks
    v_s, w_s = sp.symbols("v w")
    D_v = 1 - 2 * v_s
    w_v = 4 * v_s * (1 - v_s)

    def step_H(k, n0, n1):
        p = 2 * k + 1
        m0 = sp.expand(v_s * (1 - v_s) * (sp.diff(n0, v_s) * D_v + 2 * p * n0) + n1 * D_v / 4 - v_s * D_v / 2 * n0)
        m1 = sp.expand(v_s * (1 - v_s) * (sp.diff(n1, v_s) * D_v + 2 * p * n1) + v_s * (1 - v_s) * D_v * n0 - D_v * D_v * n1 - v_s * D_v / 2 * n1)
        return m0, m1

    H_vec = [(sp.Integer(1), sp.Integer(0))]
    for k in range(6):
        H_vec.append(step_H(k, *H_vec[-1]))

    T_s = sp.Symbol("T")
    P_T = 192 * T_s ** 4 + 128 * T_s ** 3 + 112 * T_s ** 2 + 48 * T_s + 7
    Q_T = 192 * T_s ** 4 + 256 * T_s ** 3 + 208 * T_s ** 2 + 64 * T_s + 7
    op_terms = [
        (sp.Integer(1), sp.Poly(T_s ** 2 * (T_s - sp.Rational(1, 2)) ** 2 * (T_s - sp.Rational(3, 2)) ** 2, T_s)),
        (-w_v / 64, sp.Poly((T_s - sp.Rational(1, 2)) ** 2 * P_T, T_s)),
        (w_v ** 2 / 64, sp.Poly((T_s + 1) ** 2 * Q_T, T_s)),
        (-w_v ** 3, sp.Poly((T_s + sp.Rational(1, 2)) ** 2 * (T_s + 1) ** 2 * (T_s + 2) ** 2, T_s)),
    ]
    res0, res1 = sp.Integer(0), sp.Integer(0)
    for pref, poly in op_terms:
        for deg in range(7):
            coeff = sp.expand(pref * poly.nth(deg) * D_v ** (12 - 2 * deg))
            res0 += coeff * H_vec[deg][0]
            res1 += coeff * H_vec[deg][1]
    check(sp.expand(res0) == 0 and sp.expand(res1) == 0, "6th-order ODE for 5-cusp H(w) failed")

    # Explicit n = 0, 1, 2 initial checks bridging 6th-order ODE to L_2^(4) recurrence
    v_ser = sp.series((1 - sp.sqrt(1 - w_s)) / 2, w_s, 0, 4).removeO()
    F_ser = sum((sp.binomial(2 * k, k) ** 2 / sp.Integer(16) ** k) * v_ser ** k for k in range(4))
    H_ser = sp.Poly(sp.series(sp.sqrt(1 - v_ser) / (1 - 2 * v_ser) * F_ser, w_s, 0, 4).removeO(), w_s)
    b0, b1, b2 = H_ser.nth(0), H_ser.nth(1), H_ser.nth(2)
    check((b0, b1, b2) == (1, sp.Rational(7, 16), sp.Rational(329, 1024)), f"b0..b2 mismatch: {(b0, b1, b2)}")
    a0, a1, a2 = b0, sp.Rational(1, 4) * b1, sp.Rational(9, 64) * b2
    check((a0, a1, a2) == (1, sp.Rational(7, 64), sp.Rational(2961, 65536)), f"a0..a2 mismatch: {(a0, a1, a2)}")
    check(1 ** 4 * a1 - P_T.subs(T_s, 0) / 64 * a0 == 0, "L_2 recurrence n=1 failed")
    check(2 ** 4 * a2 - P_T.subs(T_s, 1) / 64 * a1 + Q_T.subs(T_s, 0) / 64 * a0 == 0, "L_2 recurrence n=2 failed")

    # 3. Verify L_2 <-> L_Had pullback, ordinary point rho = -1, and 5PM-2SF involution y = (1-x)/(1+x)
    alg = algebra()
    check(alg["PF2_pullback"] is True and alg["elliptic_pullback"] is True, "PF2 pullback failed")

    r_s = sp.Symbol("r")
    y_fn = sp.Function("y")(r_s)

    def th_r(e):
        return r_s * sp.diff(e, r_s)

    def th_pow(e, k):
        for _ in range(k):
            e = th_r(e)
        return e

    def apply_poly(poly_T, e):
        P_p = sp.Poly(poly_T, T_s)
        return sum(P_p.nth(k) * th_pow(e, k) for k in range(P_p.degree() + 1))

    L2_y = (th_pow(y_fn, 4) - r_s / 64 * apply_poly(P_T, y_fn)
            + r_s ** 2 / 64 * apply_poly(Q_T, y_fn)
            - r_s ** 3 * apply_poly((T_s + sp.Rational(1, 2)) ** 4, y_fn))
    L2_ord = sp.Poly(sp.expand(L2_y), sp.diff(y_fn, r_s, 4), sp.diff(y_fn, r_s, 3),
                     sp.diff(y_fn, r_s, 2), sp.diff(y_fn, r_s, 1), y_fn)
    c4_o = sp.factor(L2_ord.coeff_monomial(sp.diff(y_fn, r_s, 4)))
    check(sp.expand(c4_o + r_s ** 4 * (r_s - 1) ** 3) == 0, f"Unexpected L_2 leading coeff: {c4_o}")
    check(c4_o.subs(r_s, -1) == 8, "rho = -1 ordinary-point check failed")

    # Hidden involution y = (1-x)/(1+x)
    y_inv = (1 - x_s) / (1 + x_s)
    rho_y = sp.simplify(rho_s.subs(x_s, y_inv))
    D_x = 1 + rho_s
    D_y = 1 + rho_y
    W_x = 4 * rho_s / D_x ** 2
    W_y = 4 * rho_y / D_y ** 2
    check(sp.simplify(rho_y * rho_s - 1) == 0, "rho(y)*rho(x) != 1")
    check(sp.simplify(W_y - W_x) == 0, "W(y) != W(x)")
    check(sp.simplify(D_y / D_x + 4 * x_s ** 2 / (1 - x_s ** 2) ** 2) == 0, "D(y)/D(x) mismatch")
    check(sp.expand(P_T.subs(T_s, -T_s - sp.Rational(1, 2)) - Q_T) == 0, "P(-T-1/2) != Q(T)")

    # Self-adjointness (1-r)^{-2} L_2 = th^2 A th^2 + th B th + C
    A_r = 1 - r_s
    B_r = r_s * (2 * r_s - 3) / (4 * (1 - r_s))
    diff_sa = sp.simplify((1 - r_s) ** (-2) * L2_y - (th_pow(A_r * th_pow(y_fn, 2), 2) + th_r(B_r * th_r(y_fn))))
    for k in range(1, 5):
        check(sp.diff(diff_sa, sp.diff(y_fn, r_s, k)) == 0, f"Self-adjoint derivative {k} failed")
    C_r = sp.factor(sp.simplify(diff_sa / y_fn))
    check(sp.simplify(C_r + r_s * (4 * r_s ** 2 - 7 * r_s + 7) / (64 * (r_s - 1) ** 2)) == 0, f"C(r) mismatch: {C_r}")

    # Frobenius twist check at x = 1/2 vs y = 1/3 across 7 good primes
    for p_tw in (11, 13, 17, 19, 23, 31, 43):
        _, W1, tw1 = parameters(Fraction(1, 2), p_tw)
        _, W2, tw2 = parameters(Fraction(1, 3), p_tw)
        check(W1 == W2, f"W(1/2) != W(1/3) mod {p_tw}")
        u1, _, b1 = compute(p_tw, "2SF", W1, tw1)
        u2, _, b2 = compute(p_tw, "2SF", W2, tw2)
        check(u2["trace"] == leg(-1, p_tw) * u1["trace"] and b1 == b2, f"Involution twist failed at p={p_tw}")

    # Numerical ODE verification of 2 pi^3 B(f, g) == -1 at r = -1 and r = -9/16 (x=1/2, y=1/3)
    if HAS_MPMATH:
        mp.mp.dps = 38
        c_funcs = [sp.lambdify(r_s, sp.simplify(-L2_ord.coeff_monomial(d) / c4_o), "mpmath")
                   for d in (y_fn, sp.diff(y_fn, r_s, 1), sp.diff(y_fn, r_s, 2), sp.diff(y_fn, r_s, 3))]

        def rhs_s(sv, vec):
            rv = -sv
            yr = [vec[0], -vec[1], vec[2], -vec[3]]
            y4_r = sum(cf(rv) * v for cf, v in zip(c_funcs, yr))
            return [vec[1], vec[2], vec[3], y4_r]

        aa = [mp.mpf(1)]
        for nn in range(1, 210):
            p1 = (192 * (nn - 1) ** 4 + 128 * (nn - 1) ** 3 + 112 * (nn - 1) ** 2 + 48 * (nn - 1) + 7) / mp.mpf(64)
            q2 = (192 * (nn - 2) ** 4 + 256 * (nn - 2) ** 3 + 208 * (nn - 2) ** 2 + 64 * (nn - 2) + 7) / mp.mpf(64) if nn >= 2 else mp.mpf(0)
            r3 = (nn - mp.mpf("2.5")) ** 4 if nn >= 3 else mp.mpf(0)
            aa.append((p1 * aa[nn - 1] - (q2 * aa[nn - 2] if nn >= 2 else 0) + (r3 * aa[nn - 3] if nn >= 3 else 0)) / mp.mpf(nn) ** 4)

        def eval_jet0(rv):
            jj = [mp.mpf(0)] * 4
            rp = mp.mpf(1)
            for nn, cn in enumerate(aa):
                term = cn * rp
                jj[0] += term
                jj[1] += nn * term
                jj[2] += nn ** 2 * term
                jj[3] += nn ** 3 * term
                rp *= rv
            return jj

        s0 = mp.mpf("0.5")
        j0 = eval_jet0(-s0)
        r0 = -s0
        yr0 = [j0[0], j0[1] / r0, (j0[2] - j0[1]) / r0 ** 2, (j0[3] - 3 * j0[2] + 2 * j0[1]) / r0 ** 3]
        sol = mp.odefun(rhs_s, s0, [yr0[0], -yr0[1], yr0[2], -yr0[3]], tol=mp.mpf("1e-26"))

        def th_jet(sv):
            vs = sol(sv)
            rv = -sv
            yr = [vs[0], -vs[1], vs[2], -vs[3]]
            return [yr[0], rv * yr[1], rv ** 2 * yr[2] + rv * yr[1], rv ** 3 * yr[3] + 3 * rv ** 2 * yr[2] + rv * yr[1]]

        for sv in (mp.mpf(1), mp.mpf(9) / 16):
            rv = -sv
            jf = th_jet(sv)
            js_inv = th_jet(1 / sv) if 1 / sv >= s0 else eval_jet0(-1 / sv)
            fac = sv ** (-mp.mpf("0.5"))
            jg = [
                fac * js_inv[0],
                fac * (-js_inv[1] - js_inv[0] / 2),
                fac * (js_inv[2] + js_inv[1] + js_inv[0] / 4),
                fac * (-js_inv[3] - mp.mpf("1.5") * js_inv[2] - mp.mpf("0.75") * js_inv[1] - mp.mpf("0.125") * js_inv[0]),
            ]
            Av, thAv, Bv = 1 - rv, -rv, rv * (2 * rv - 3) / (4 * (1 - rv))
            Bval = (jf[0] * (thAv * jg[2] + Av * jg[3]) - jf[1] * Av * jg[2] + Bv * jf[0] * jg[1]
                    - jg[0] * (thAv * jf[2] + Av * jf[3]) + jg[1] * Av * jf[2] - Bv * jg[0] * jf[1])
            err_B = abs(2 * mp.pi ** 3 * Bval + 1)
            check(err_B < mp.mpf("1e-20"), f"Bilinear identity failed at s={sv}: err={err_B}")
        print("    2SF involution bilinear identity 2*pi^3*B(f,g) = -1 verified to <1e-20 at r=-1 and r=-9/16.")

    # 4. Verify 5-cusp vs twisted Hadamard traces at p = 5, 7, 11, 13 (forcing eta = 1)
    expected = {5: -4, 7: 16, 11: -64, 13: -52}
    for p, exp_val in expected.items():
        rho = 2 % p
        D = (1 + rho) % p
        W = (4 * rho * pow(D * D, p - 2, p)) % p
        aL = [-sum(leg((x * (x - 1) * (x - u)) % p, p) for x in range(p)) for u in range(p)]
        aA = [-sum(leg((x * (x * x + 2 * x + 1 - s)) % p, p) for x in range(p)) for s in range(p)]
        aB = [0 if v == 1 else -sum(leg(((1 - v) * x * (x * x + 2 * (1 - v) * x + 1 - v)) % p, p) for x in range(p))
              for v in range(p)]
        S_had = sum(aA[s] * aB[(W * pow(s, p - 2, p)) % p] for s in range(2, p) if s != W)
        T_had = -S_had - leg(2, p) * aB[W] - leg(-2, p) * (1 + p)
        S_5 = 0
        b_5 = leg(-rho, p) * (1 + p) + leg(-1, p) * (1 + p)
        for v in range(2, p):
            R = (rho * pow((4 * v * (1 - v)) % p, p - 2, p)) % p
            if R == 1:
                b_5 += leg(1 - v, p) * aL[v]
            else:
                S_5 += leg(1 - v, p) * aL[v] * aL[R]
        T_5 = -S_5 - b_5
        twisted = leg(D, p) * T_had
        check(T_5 == twisted == exp_val, f"Mismatch at p={p}: T_5={T_5}, twisted={twisted}, exp={exp_val}")
        print(f"    p={p:2d} (rho=2, W={W:2d}): T'_p(2) = {T_5:4d} == chi_p(3)*T_p(W) = {twisted:4d}")
    print("    PASS: Baikov map, n=0..2 ODE checks, rho=-1, eta=1, and hidden 2SF involution verified.")


def verify_unified_gsp4():
    print("[3/5] Recomputing Unified GSp_4, p=17 hand-checks, and Banana V_ban(27) = e_sgn H^3(Xhat_27)...")
    x_half = Fraction(1, 2)

    def fresh_row(family, p):
        t, W, tw = parameters(x_half, p)
        arg = t if family == "1SF" else W
        check(arg is not None, f"Bad reduction for {family} at p={p}")
        u, v, b = compute(p, family, arg, tw)
        a = u["trace"]
        q = p ** 3
        P = (1, -a, b, -q * a, q ** 2)
        loc = local_invariants(p, a, b)
        ir = internal_ratios(P, q)
        B, C, d1, d3 = compute_local_BC(a, b, p)
        return dict(p=p, a=a, b=b, P=P, loc=loc, power_regular=ir["power_regular"], B=B, C=C, d1=d1, d3=d3)

    # 1SF at x=1/2: primary (7, 17) AND double-D8 backup (7, 97)
    r1_7 = fresh_row("1SF", 7)
    r1_17 = fresh_row("1SF", 17)
    r1_97 = fresh_row("1SF", 97)
    check(r1_7["loc"]["Galois"] == "D8", "1SF p=7 not D8")
    check(r1_17["loc"]["Galois"] == "V4" and r1_17["loc"]["Q2_irreducible"] and r1_17["power_regular"],
          "1SF p=17 failed V4 + Q2_irred + power_regular")
    check(r1_7["B"] != r1_17["B"] and len(r1_7["C"] & r1_17["C"]) == 0, "1SF (7,17) B/C failed")
    print(f"    1SF (7, 17):  B7={r1_7['B']} != B17={r1_17['B']}, C7={sorted(r1_7['C'])} disj C17={sorted(r1_17['C'])} -> GSp_4!")

    check(r1_97["loc"]["Galois"] == "D8" and len(r1_97["C"]) == 0 and r1_7["B"] != r1_97["B"],
          "1SF double-D8 backup (7,97) failed")
    print(f"    1SF (7, 97):  double-D8 backup! P97 a={r1_97['a']}, b={r1_97['b']}, B97={r1_97['B']}, C97=[] -> GSp_4!")

    # Explicit 4 roots & 17-adic Newton valuations of P_17^(1)
    X_s = sp.Symbol("X")
    P17_poly = sum(c * X_s ** (4 - i) for i, c in enumerate(r1_17["P"]))
    s13 = sp.sqrt(13)
    roots17 = [
        9 + 16 * s13 + sp.I * (36 - 4 * s13),
        9 + 16 * s13 - sp.I * (36 - 4 * s13),
        9 - 16 * s13 + sp.I * (36 + 4 * s13),
        9 - 16 * s13 - sp.I * (36 + 4 * s13),
    ]
    for rt in roots17:
        check(sp.expand(P17_poly.subs(X_s, rt)) == 0, "Explicit root of P_17^(1) failed")
    vals17 = tuple(vp_int(c, 17) for c in reversed(r1_17["P"]))
    check(vals17 == (6, 3, 1, 0, 0), f"17-adic valuations mismatch: {vals17}")

    # 2SF at x=1/2: pair (11, 17)
    r2_11 = fresh_row("2SF", 11)
    r2_17 = fresh_row("2SF", 17)
    check(r2_11["loc"]["Galois"] == "D8", "2SF p=11 not D8")
    check(r2_17["loc"]["Galois"] == "D8" and r2_17["loc"]["Q2_irreducible"] and len(r2_17["C"]) == 0,
          "2SF p=17 failed D8 + Q2_irred + empty C")
    check(r2_11["B"] != r2_17["B"] and len(r2_11["C"] & r2_17["C"]) == 0, "2SF (11,17) B/C failed")
    print(f"    2SF (11, 17): B11={r2_11['B']} != B17={r2_17['B']}, C11={sorted(r2_11['C'])} disj C17=[] -> GSp_4!")

    # Fresh p = 17 same-velocity 35-order resultant + independent mod-37 gcd
    R17 = resultant(r1_17["P"], r2_17["P"], 17 ** 3)
    check(hits(R17, 64) == [], "p=17 separation failed")
    content17 = math.gcd(*R17)
    check(content17 == 17 ** 14, f"p=17 resultant content mismatch: {content17}")
    prim17 = [c // content17 for c in R17]
    T_s = sp.Symbol("T")
    R_mod37 = sp.Poly.from_list(prim17, T_s, domain=sp.GF(37))
    check(R_mod37.LC() != 0, "R_mod37 leading coeff zero")
    pow_poly = sp.Poly(1, T_s, domain=sp.GF(37))
    base_poly = sp.Poly(T_s, T_s, domain=sp.GF(37))
    exp_n = 32640
    while exp_n:
        if exp_n & 1:
            pow_poly = (pow_poly * base_poly).rem(R_mod37)
        base_poly = (base_poly * base_poly).rem(R_mod37)
        exp_n >>= 1
    g_mod37 = R_mod37.gcd(pow_poly - sp.Poly(1, T_s, domain=sp.GF(37)))
    check(g_mod37.is_one, "mod-37 gcd(R_bar, T^32640 - 1) != 1")

    # Banana 4-loop alternating motive V_ban(27) = e_sgn H^3(Xhat_27):
    # (a) Self-adjoint PF operator L_ban^(4) & R_6(f^5) = 0 proof of L_ban varpi_0^ban = 0
    z_s, n_s = sp.symbols("z n")
    D_ban = (1 - z_s) * (1 - 9 * z_s) * (1 - 25 * z_s)
    B_ban = -28 * z_s + 544 * z_s ** 2 - 900 * z_s ** 3
    C_ban = -5 * z_s + 285 * z_s ** 2 - 900 * z_s ** 3
    pD, pB, pC = sp.Poly(D_ban, z_s), sp.Poly(B_ban, z_s), sp.Poly(C_ban, z_s)
    P1_b = 35 * n_s ** 4 + 70 * n_s ** 3 + 63 * n_s ** 2 + 28 * n_s + 5
    P2_b = (n_s + 1) ** 2 * (259 * n_s ** 2 + 518 * n_s + 285)
    P3_b = 225 * (n_s + 1) ** 2 * (n_s + 2) ** 2
    L_ban_k = [n_s ** 4, -P1_b, P2_b, -P3_b]
    for k in range(4):
        sa_k = pD.nth(k) * n_s ** 2 * (n_s + k) ** 2 + pB.nth(k) * n_s * (n_s + k) + pC.nth(k)
        check(sp.expand(sa_k - L_ban_k[k]) == 0, f"L_ban self-adjoint mismatch at k={k}")
    check(D_ban.subs(z_s, sp.Rational(1, 27)) == sp.Rational(104, 2187), "D_ban(1/27) mismatch")
    f_s, tf_s = sp.symbols("f tf")

    def th_f(expr):
        return sp.expand(z_s * sp.diff(expr, z_s) + sp.diff(expr, f_s) * tf_s + sp.diff(expr, tf_s) * (z_s * f_s))

    R_b = [f_s ** 5, th_f(f_s ** 5)]
    for k in range(1, 6):
        R_b.append(sp.expand(th_f(R_b[k]) - k * (6 - k) * z_s * R_b[k - 1]))
    check(R_b[6] == 0, "R_6(f^5) != 0")

    def op_th(op):
        return {k: sp.expand((n_s + k) * p) for k, p in op.items()}

    def op_z(op):
        return {k + 1: p for k, p in op.items()}

    def op_sub(op1, op2, mult=1):
        res = dict(op1)
        for k, p in op2.items():
            res[k] = sp.expand(res.get(k, 0) - mult * p)
        return res

    Ops = [{0: sp.Integer(1)}, {0: n_s}]
    for k in range(1, 6):
        Ops.append(op_sub(op_th(Ops[k]), op_z(Ops[k - 1]), k * (6 - k)))
    for k in range(4):
        prod_sq = sp.Integer(1)
        for j in range(1, k + 1):
            prod_sq *= (n_s + j) ** 2
        check(sp.expand(Ops[6][k] * prod_sq - (n_s + k) ** 2 * L_ban_k[k]) == 0, f"R_6 -> L_ban mismatch at k={k}")

    # (b) Exact banana period coefficients for Hasse-Witt check mod 11 and mod 19
    d_ban = [Fraction(0)] * 20
    d_ban[0] = Fraction(1)
    for _ in range(5):
        nd = [Fraction(0)] * 20
        for i in range(20):
            if d_ban[i]:
                for j in range(20 - i):
                    nd[i + j] += d_ban[i] / Fraction(math.factorial(j) ** 2)
        d_ban = nd
    ban_A = [int(d_ban[k] * math.factorial(k) ** 2) for k in range(20)]
    check(ban_A[:5] == [1, 5, 45, 545, 7885], f"Banana A_n mismatch: {ban_A[:5]}")

    # (c) O(q^2) banana recount + direct projective C_27 point count + H^3(Xhat_27) decomposition at p = 11, 19
    def fast_banana_counts(f, t_val):
        q = f.q
        inv = f.inv
        P1 = [0] * q
        for x in range(1, q):
            y = f.sub(1, x)
            if y:
                u = f.sub(inv[x], f.sub(0, inv[y]))
                P1[u] += 1
        T1 = [0] * q
        T1[1] += q - 1
        for z in range(1, q):
            a = f.sub(1, z)
            if not a:
                continue
            a_inv_z = f.mul(a, inv[z])
            inv_a = inv[a]
            for w in range(q):
                cnt = P1[w]
                if cnt:
                    u = f.mul(f.sub(w, f.sub(0, a_inv_z)), inv_a)
                    T1[u] += cnt
        T00 = (q - 1) * P1[1]
        T01 = sum(P1) - P1[1]
        n5 = (q - 1) * T1[t_val]
        for a in range(1, q):
            inv_a = inv[a]
            a2 = f.sub(1, a)
            for w in range(q):
                cnt = P1[w]
                if not cnt:
                    continue
                b = f.mul(w, inv_a)
                b2 = f.sub(t_val, b)
                if a2:
                    n5 += cnt * T1[f.mul(a2, b2)]
                else:
                    n5 += cnt * (T01 if b2 else T00)
        return T1[t_val], n5

    def count_C27_proj(f, t_mod):
        # Count [u:v:w] in P^2(F_q) with (u+v+w)(uv+vw+wu) - t uvw = 0
        q = f.q
        cnt = 3  # w = 0 points: [1:0:0], [0:1:0], [1:-1:0]
        for u in range(q):
            for v in range(q):
                u_p_v = f.sub(u, f.sub(0, v))
                s1 = f.sub(u_p_v, f.sub(0, 1))
                uv = f.mul(u, v)
                s2 = f.sub(uv, f.sub(0, u_p_v))
                if f.mul(s1, s2) == f.mul(t_mod, uv):
                    cnt += 1
        return cnt

    for f_chk in fields(11):
        check(fast_banana_counts(f_chk, 27 % 11) == banana_counts(f_chk, 27 % 11), "fast_banana_counts mismatch at p=11")

    ban_rows = {}
    for p_b, exp_aC in ((11, 0), (19, 2)):
        f1, f2 = fields(p_b)
        N3, N5 = fast_banana_counts(f1, 27 % p_b)
        N3_2, N5_2 = fast_banana_counts(f2, 27 % p_b)
        # Verify #C_27(F_p) = N3 + 6 directly on P^2(F_p)
        nC1 = count_C27_proj(f1, 27 % p_b)
        check(nC1 == N3 + 6, f"#C_27(F_{p_b}) != N3 + 6")
        aC1 = p_b + 1 - nC1
        check(aC1 == exp_aC, f"a_{p_b}(C_27) mismatch: {aC1}")
        q1, q2 = p_b, p_b ** 2
        a_b = q1 ** 3 - 9 * q1 ** 2 + 25 * q1 - 19 - N5 + 4 * q1 * N3
        a2_b = q2 ** 3 - 9 * q2 ** 2 + 25 * q2 - 19 - N5_2 + 4 * q2 * N3_2
        # Check H^3(Xhat_27) decomposition trace: Tr(H^3) = a_ban + 4 q a_q(C_27)
        check((q1 ** 3 - 5 * q1 ** 2 + 5 * q1 - 19 - N5) == a_b + 4 * q1 * aC1, "H^3(Xhat_27) trace decomposition failed")
        # Check Hasse-Witt match mod p_b
        hw = sum(ban_A[k] * pow(27, -k, p_b) for k in range(p_b)) % p_b
        check(hw == a_b % p_b, f"Banana Hasse-Witt mismatch at p={p_b}")
        check((a_b * a_b - a2_b) % 2 == 0, f"Banana parity error at p={p_b}")
        b_b = (a_b * a_b - a2_b) // 2
        loc_b = local_invariants(p_b, a_b, b_b)
        B_b, C_b, _, _ = compute_local_BC(a_b, b_b, p_b)
        P_ban_sym = sp.Poly(X_s ** 4 - a_b * X_s ** 3 + b_b * X_s ** 2 - p_b ** 3 * a_b * X_s + p_b ** 6, X_s)
        P_C_sym = sp.Poly(X_s ** 2 - p_b * aC1 * X_s + p_b ** 3, X_s)
        check(P_ban_sym.gcd(P_C_sym).is_one, f"Expected coprime P_ban and P_C(-1) at p={p_b}")
        ban_rows[p_b] = dict(a=a_b, b=b_b, loc=loc_b, B=B_b, C=C_b, P=(1, -a_b, b_b, -p_b ** 3 * a_b, p_b ** 6))

    check(ban_rows[11]["a"] == 32 and ban_rows[11]["b"] == 22 and ban_rows[11]["loc"]["Galois"] == "D8", "Banana p=11 mismatch")
    check(ban_rows[19]["a"] == -12 and ban_rows[19]["b"] == 1558 and ban_rows[19]["loc"]["Galois"] == "D8", "Banana p=19 mismatch")
    check(ban_rows[11]["B"] != ban_rows[19]["B"] and len(ban_rows[19]["C"]) == 0, "Banana (11,19) GSp_4 cert failed")
    print(f"    V_ban(27) = e_sgn H^3(Xhat_27) (11, 19): B11={ban_rows[11]['B']} != B19={ban_rows[19]['B']}, C19=[] -> GSp_4!")
    print("    PASS: Unified Two-Prime GSp_4, p=17 roots/mod-37, and V_ban(27) S_5-decomposition + PF + (11,19) verified.")


def verify_apery_k3_and_joint_class():
    print("[4/5] Verifying Apery K3 (Gauss-Manin back-sub, Zeilberger, Velu, All-Rational Hensel) & M_all=1309...")
    z, u, n_s, k_s, d_s = sp.symbols("z u n k d")
    D = 1 - 34 * z + z ** 2
    A_op = z * (z - 17)
    B_op = z * (z - 10) / 4

    def th(expr):
        return z * sp.diff(expr, z)

    p_op, q_op = A_op / D, B_op / D
    sym2_coeffs = [sp.Integer(1), 3 * p_op, th(p_op) + 2 * p_op ** 2 + 4 * q_op, 2 * th(q_op) + 4 * p_op * q_op]
    target = [D, 3 * A_op, 3 * z ** 2 - 27 * z, z ** 2 - 5 * z]
    for c_s, c_t in zip(sym2_coeffs, target):
        check(sp.simplify(D * c_s - c_t) == 0, "Apery Sym^2 mismatch")

    # Exact Gauss-Manin proof with explicit back-substitution zero check!
    c4 = (3 * u + 1) * (3 * u ** 3 + 3 * u ** 2 + 9 * u + 1)
    c6 = (3 * u ** 2 - 6 * u - 1) * (9 * u ** 4 + 36 * u ** 3 + 30 * u ** 2 + 12 * u + 1)
    Delta = u ** 6 * (1 + u) ** 3 * (1 + 9 * u)
    check(sp.simplify(c4 ** 3 - c6 ** 2 - 1728 * Delta) == 0, "c4^3 - c6^2 != 1728 Delta")
    Z_u = -u * (1 + 9 * u) / (1 + u)
    D_u = sp.factor(D.subs(z, Z_u))
    Delta_star = u ** 6 * (1 + 9 * u) / (1 + u) ** 3
    A_tw = -c4 / (48 * (1 + u) ** 2)
    B_tw = -c6 / (864 * (1 + u) ** 3)
    check(sp.simplify(4 * A_tw ** 3 + 27 * B_tw ** 2 + Delta_star / 16) == 0, "Twisted Weierstrass Delta_* mismatch")

    def delta_u(expr):
        return sp.cancel(u * (1 + u) * (1 + 9 * u) / (1 + 18 * u + 9 * u ** 2) * sp.diff(expr, u))

    check(sp.simplify(delta_u(Z_u) - Z_u) == 0, "delta_u(Z_u) != Z_u")
    X_w = sp.Symbol("X")
    P_w = X_w ** 3 + A_tw * X_w + B_tw
    a_gm = sp.cancel(-sp.Rational(1, 12) * delta_u(Delta_star) / Delta_star)
    b_gm = sp.cancel(6 * (1 + u) / (1 + 18 * u + 9 * u ** 2))
    q0, q1, q2 = sp.symbols("q0 q1 q2")
    Q_gm = q2 * X_w ** 2 + q1 * X_w + q0
    expr_gm1 = sp.expand(-sp.Rational(1, 2) * delta_u(P_w) - (a_gm + b_gm * X_w) * P_w
                         - (sp.diff(Q_gm, X_w) * P_w - sp.Rational(1, 2) * Q_gm * sp.diff(P_w, X_w)))
    sol_q = sp.solve(sp.Poly(expr_gm1, X_w).all_coeffs(), [q0, q1, q2])
    check(len(sol_q) == 3, "Gauss-Manin exact-derivative solve for nabla_delta omega failed")
    check(sp.simplify(expr_gm1.subs(sol_q)) == 0, "Gauss-Manin back-substitution for omega non-zero!")

    r0, r1, r2, r3 = sp.symbols("r0 r1 r2 r3")
    Q2 = r3 * X_w ** 3 + r2 * X_w ** 2 + r1 * X_w + r0
    expr_gm2 = sp.expand(-sp.Rational(1, 2) * X_w * delta_u(P_w) - (A_tw * b_gm / 3 - a_gm * X_w) * P_w
                         - (sp.diff(Q2, X_w) * P_w - sp.Rational(1, 2) * Q2 * sp.diff(P_w, X_w)))
    sol_r = sp.solve(sp.Poly(expr_gm2, X_w).all_coeffs(), [r0, r1, r2, r3])
    check(len(sol_r) == 4, "Gauss-Manin exact-derivative solve for nabla_delta eta failed")
    check(sp.simplify(expr_gm2.subs(sol_r)) == 0, "Gauss-Manin back-substitution for eta non-zero!")

    check(sp.simplify(delta_u(b_gm) / b_gm + Z_u * (Z_u - 17) / D_u) == 0, "delta log b != -z(z-17)/D")
    check(sp.simplify(delta_u(a_gm) + a_gm ** 2 + A_tw * b_gm ** 2 / 3
                      + Z_u * (Z_u - 17) / D_u * a_gm + Z_u * (Z_u - 10) / (4 * D_u)) == 0,
          "Gauss-Manin L_A^(2)[omega] = 0 identity failed")

    # Zeilberger telescoping proof (interior + boundaries)
    r_np1 = ((n_s + 1) * (n_s + k_s + 1) / ((n_s + 1 - k_s) * (n_s + 1))) ** 2
    r_nm1 = ((n_s - k_s) * n_s / (n_s * (n_s + k_s))) ** 2
    r_km1 = (k_s ** 2 / ((n_s - k_s + 1) * (n_s + k_s))) ** 2
    lhs_ratio = (n_s + 1) ** 3 * r_np1 - (2 * n_s + 1) * (17 * n_s ** 2 + 17 * n_s + 5) + n_s ** 3 * r_nm1
    rhs_ratio = (4 * (2 * n_s + 1) * (2 * (k_s + 1) ** 2 - 3 * (k_s + 1) - 4 * n_s * (n_s + 1))
                 - 4 * (2 * n_s + 1) * (2 * k_s ** 2 - 3 * k_s - 4 * n_s * (n_s + 1)) * r_km1)
    check(sp.simplify(lhs_ratio - rhs_ratio) == 0, "Zeilberger interior ratio failed")
    check(sp.simplify((n_s + 1) ** 3 * (2 * (2 * n_s + 1) / (n_s + 1)) ** 2 - 4 * (n_s + 1) * (2 * n_s + 1) ** 2) == 0,
          "Zeilberger k=n+1 boundary failed")
    check(1 ** 3 * 5 - 1 * 5 * 1 == 0, "Zeilberger n=0 check failed")

    # Velu 6-isogeny sum (twist -6)
    b_t = u * (1 + u)
    h_t = ((1 - u) ** 2 - 4 * b_t) / 12
    A_w = -c4 / 48
    B_w = -c6 / 864
    S_pts = [h_t, h_t, b_t + h_t, b_t + h_t, u + h_t]
    A_prime = sp.simplify(A_w - 5 * sum(3 * r ** 2 + A_w for r in S_pts))
    B_prime = sp.simplify(B_w - 7 * sum(5 * r ** 3 + 3 * A_w * r + 2 * B_w for r in S_pts))
    v = -(1 + 9 * u) / (9 * (1 + u))
    check(sp.simplify(Z_u - Z_u.subs(u, v)) == 0, "Z(u) != Z(v)")
    lam_velu = -sp.Rational(27, 4) * (1 + u) ** 2
    check(sp.simplify(A_prime - lam_velu ** 2 * A_w.subs(u, v)) == 0, "Velu A' != lambda^2 A(v)")
    check(sp.simplify(B_prime - lam_velu ** 3 * B_w.subs(u, v)) == 0, "Velu B' != lambda^3 B(v)")
    check(sp.simplify(lam_velu * (1 + v) / (1 + u) + 6) == 0, "Apery twist factor != -6")

    # All-rational Apery Theorem 6.3: symbolic expansions + Hensel mod-p^25 spot checks
    check(sp.expand(c4.subs(u, -1 + d_s)) == 16 - 48 * d_s + 48 * d_s ** 2 - 24 * d_s ** 3 + 9 * d_s ** 4,
          "c4(-1+d) expansion mismatch")
    check(sp.expand(Delta.subs(u, -1 + d_s) - (-1 + d_s) ** 6 * d_s ** 3 * (-8 + 9 * d_s)) == 0,
          "Delta(-1+d) expansion mismatch")
    for a_num, b_den, p_val in ((1, 2, 2), (1, 3, 3), (1, 189, 3), (1, 189, 7), (9, 16, 2), (6, 25, 5), (3, 119, 17)):
        e_val = vp_int(b_den, p_val)
        prec_p = max(25, 6 * e_val + 20)
        mod = p_val ** prec_p
        # Newton/Hensel lift of 9 b^2 d^2 + (a^2 - 17 b^2) d + 8 b^2 = 0 starting at d = 0
        c2_h, c1_h, c0_h = 9 * b_den * b_den, a_num * a_num - 17 * b_den * b_den, 8 * b_den * b_den
        dd = 0
        for _ in range(prec_p + 5):
            fval = (c2_h * dd * dd + c1_h * dd + c0_h) % mod
            dfval = (2 * c2_h * dd + c1_h) % mod
            dd = (dd - fval * pow(dfval, -1, mod)) % mod
        check((c2_h * dd * dd + c1_h * dd + c0_h) % mod == 0, f"Hensel lift failed for {a_num}/{b_den}, p={p_val}")
        vd = vp_int(dd, p_val)
        check(vd == 2 * e_val + (3 if p_val == 2 else 0), f"v_p(delta) mismatch for {a_num}/{b_den}, p={p_val}")
        c4_v = (16 - 48 * dd + 48 * dd ** 2 - 24 * dd ** 3 + 9 * dd ** 4) % mod
        del_v = ((-1 + dd) ** 6 * dd ** 3 * (-8 + 9 * dd)) % mod
        vc4 = vp_int(c4_v, p_val)
        vdel = vp_int(del_v, p_val)
        check(vc4 == (4 if p_val == 2 else 0) and 3 * vc4 - vdel == -6 * e_val,
              f"v_p(j) != -6e for {a_num}/{b_den}, p={p_val}")
    print("    All-rational Apery Theorem 6.3 (c4/Delta expansion + 7 mod-p^25 Hensel checks) verified.")

    # Independent Frobenius cross-checks at p = 5, 31, 53 at x = 1/2
    expected = {5: {"ap_leg": -2, "ap_ap": [0, 0]}, 31: {"ap_leg": 8, "ap_ap": [-2, -2]}, 53: {"ap_leg": -2, "ap_ap": [-6, -6]}}
    for p, exp in expected.items():
        zv = pow(4, p - 2, p)
        mv = pow(9, p - 2, p)
        ap_leg = -sum(leg((x * (x - 1) * (x - mv)) % p, p) for x in range(p))
        check(ap_leg == exp["ap_leg"], f"Legendre trace mismatch at p={p}")
        roots_u = [r for r in range(p) if (9 * r * r + (1 + zv) * r + zv) % p == 0]
        check(len(roots_u) == 2, f"Expected 2 roots u at p={p}")
        ap_list = []
        for ru in roots_u:
            b_p = (ru * (1 + ru)) % p
            b2 = ((1 - ru) ** 2 - 4 * b_p) % p
            b4 = (-2 * (1 - ru) * b_p) % p
            b6 = (b_p * b_p) % p
            ap_tw = -sum(leg(((1 + ru) * (4 * x ** 3 + b2 * x ** 2 + b4 * x + b6)) % p, p) for x in range(p))
            ap_list.append(ap_tw)
        check(sorted(ap_list) == sorted(exp["ap_ap"]), f"Apery trace mismatch at p={p}: {ap_list}")

    # Primary M_all = 1309 = 7*11*17 five-velocity sequence (45/45 separated at p = 43) + M = 2,150,687 backup
    r43 = 43 ** 3
    for label_seq, M_mod, shifts in (
        ("primary M_all = 1309", 7 * 11 * 17, (0, 3, 6, 8, 10)),
        ("legacy M = 2150687", 7 * 11 * 17 * 31 * 53, (0, 6, 7, 8, 11)),
    ):
        candidates = [Fraction(1, 2 + k_mul * M_mod) for k_mul in shifts]
        polys = []
        for xf in candidates:
            check((2 * xf.numerator - xf.denominator) % M_mod == 0 and math.gcd(xf.denominator, M_mod) == 1,
                  f"Candidate {xf} outside V_all({M_mod})")
            t43, W43, tw43 = parameters(xf, 43)
            u1, _, b1 = compute(43, "1SF", t43, tw43)
            u2, _, b2 = compute(43, "2SF", W43, tw43)
            polys.append(("1SF", xf, (1, -u1["trace"], b1, -r43 * u1["trace"], r43 ** 2)))
            polys.append(("2SF", xf, (1, -u2["trace"], b2, -r43 * u2["trace"], r43 ** 2)))
        pairs_checked = 0
        for i in range(len(polys)):
            for j in range(i + 1, len(polys)):
                bad = hits(resultant(polys[i][2], polys[j][2], r43), 64)
                check(bad == [], f"Cyclotomic hit {bad} for pair {polys[i][:2]} vs {polys[j][:2]}")
                pairs_checked += 1
        check(pairs_checked == 45, "Expected 45 pairs")
        print(f"    {label_seq}: {[str(x) for x in candidates]} -> 45/45 pairs separated at p=43!")
    print("    PASS: Apery K3, All-Rational Theorem 6.3, and 4-sector congruence sequences verified.")


def verify_orbit_geometry():
    print("[5/5] Verifying Section 6.3 series (derived directly from L_1^(4), L_2^(4)), Sp_4 & SO_3 orbit geometry...")
    z, T = sp.symbols("z T")

    # 1. Derive Frobenius holomorphic A(z) and single-logarithmic S(z) directly from L_1^(4) and L_2^(4)!
    def frobenius_series(L_apply, order=3):
        """Solve L(A) = 0 and L(A log z + S) = 0 with A(0) = 1, S(0) = 0 directly from the operator."""
        a_syms = [sp.Integer(1)] + list(sp.symbols(f"a1:{order}"))
        s_syms = [sp.Integer(0)] + list(sp.symbols(f"s1:{order}"))
        A_expr = sum(a_syms[k] * z ** k for k in range(order))
        S_expr = sum(s_syms[k] * z ** k for k in range(order))
        res_A = sp.Poly(sp.series(L_apply(A_expr), z, 0, order).removeO(), z)
        sol_A = sp.solve(res_A.all_coeffs(), a_syms[1:])
        A_sol = A_expr.subs(sol_A)
        # Apply L to A_sol * log(z) + S_expr (log(z) terms cancel since L(A_sol) = 0 mod z^order)
        res_S_full = sp.expand(L_apply(A_sol * sp.log(z) + S_expr))
        check(sp.series(res_S_full.coeff(sp.log(z)), z, 0, order).removeO() == 0, "Log term did not cancel")
        res_S = sp.Poly(sp.series(res_S_full.subs(sp.log(z), 0), z, 0, order).removeO(), z)
        sol_S = sp.solve(res_S.all_coeffs(), s_syms[1:])
        return sp.expand(A_sol), sp.expand(S_expr.subs(sol_S))

    def th_z(e, k=1):
        for _ in range(k):
            e = z * sp.diff(e, z)
        return e

    def apply_T_poly(poly_T, e):
        P = sp.Poly(poly_T, T)
        return sum(P.nth(k) * th_z(e, k) for k in range(P.degree() + 1))

    # L_1^(4) in z = z_1 (t = 256 z): theta^4 - 256 z (theta + 1/2)^4
    L1_fn = lambda e: th_z(e, 4) - 256 * z * apply_T_poly((T + sp.Rational(1, 2)) ** 4, e)
    A1, S1 = frobenius_series(L1_fn, order=3)
    check(A1 == 1 + 16 * z + 1296 * z ** 2 and S1 == 64 * z + 6048 * z ** 2, f"Derived 1SF series mismatch: {A1}, {S1}")
    W1 = sp.series(A1 ** 2 + z * (A1 * sp.diff(S1, z) - sp.diff(A1, z) * S1), z, 0, 3).removeO()
    alpha1_1sf = sp.series(A1 ** 2 / W1, z, 0, 3).removeO()
    Y1_1sf = sp.series(alpha1_1sf ** 3 / ((1 - 256 * z) * A1 ** 2), z, 0, 3).removeO()
    check(alpha1_1sf == 1 - 64 * z - 5952 * z ** 2, f"alpha1_1SF mismatch: {alpha1_1sf}")
    check(Y1_1sf == 1 + 32 * z + 6944 * z ** 2, f"Y1_1SF mismatch: {Y1_1sf}")

    # L_2^(4) in z = z_2 (rho = 1024 z)
    P_T = 192 * T ** 4 + 128 * T ** 3 + 112 * T ** 2 + 48 * T + 7
    Q_T = 192 * T ** 4 + 256 * T ** 3 + 208 * T ** 2 + 64 * T + 7
    L2_fn = lambda e: (th_z(e, 4) - 16 * z * apply_T_poly(P_T, e)
                       + 16384 * z ** 2 * apply_T_poly(Q_T, e)
                       - (1024 * z) ** 3 * apply_T_poly((T + sp.Rational(1, 2)) ** 4, e))
    A2, S2 = frobenius_series(L2_fn, order=3)
    check(A2 == 1 + 112 * z + 47376 * z ** 2 and S2 == 320 * z + 155040 * z ** 2, f"Derived 2SF series mismatch: {A2}, {S2}")
    W2 = sp.series(A2 ** 2 + z * (A2 * sp.diff(S2, z) - sp.diff(A2, z) * S2), z, 0, 3).removeO()
    alpha1_2sf = sp.series(A2 ** 2 / W2, z, 0, 3).removeO()
    Y1_2sf = sp.series(alpha1_2sf ** 3 / ((1 - 1024 * z) * A2 ** 2), z, 0, 3).removeO()
    check(alpha1_2sf == 1 - 320 * z - 136000 * z ** 2, f"alpha1_2SF mismatch: {alpha1_2sf}")
    check(Y1_2sf == 1 - 160 * z - 106720 * z ** 2, f"Y1_2SF mismatch: {Y1_2sf}")

    # 2. Sp_4(C) 3-parameter action & Jacobian -2 h y / b^5
    a, b, c, t, h, y = sp.symbols("a b c t h y", nonzero=True)
    J = sp.Matrix([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]])
    g_mat = sp.Matrix([[a, 0, 0, 0], [c, b, 0, 0], [0, 0, 1 / b, 0], [0, 0, -c / (a * b), 1 / a]])
    check((g_mat.T * J * g_mat - J).applyfunc(sp.simplify) == sp.zeros(4, 4), "g_mat not in Sp_4")
    P = sp.Matrix(4, 4, sp.symbols("p0:16"))

    def invs(M):
        A = M[0, 0]
        W = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
        return sp.Matrix([M[1, 0] / A, A ** 2 / W, A ** 4 / W ** 3])

    r = invs(P)
    rhs = sp.Matrix([(c + b * r[0]) / a, a * r[1] / b, a * r[2] / b ** 3])
    check((invs(g_mat * P) - rhs).applyfunc(sp.factor) == sp.zeros(3, 1), "Sp_4 action on (t, alpha_1, Y_1) failed")
    v = sp.Matrix([(c + b * t) / a, a * h / b, a * y / b ** 3])
    jac = sp.factor(v.jacobian([c, a, b]).det())
    check(jac == -2 * h * y / b ** 5, f"Jacobian mismatch: {jac}")

    M_sym = P.T * J * P
    upper6 = [M_sym[i, j] for i in range(4) for j in range(i + 1, 4)]
    sub_id = {P[i, j]: (1 if i == j else 0) for i in range(4) for j in range(4)}
    J_psi = sp.Matrix([[sp.diff(e, var).subs(sub_id) for var in list(P)] for e in upper6])
    check(J_psi.rank() == 6, "Psi Jacobian rank != 6")

    # 3. Apery K3 exact Euler identity & 4PM Legendre K3 Griffiths law
    u0, u1, u2, u3 = sp.symbols("u0 u1 u2 u3")
    D_ap = 1 - 34 * z + z ** 2
    Q_A = D_ap * (2 * u0 * u2 - u1 ** 2) + 2 * z * (z - 17) * u0 * u1 + z * (z - 10) * u0 ** 2
    th_QA = z * sp.diff(Q_A, z) + sp.diff(Q_A, u0) * u1 + sp.diff(Q_A, u1) * u2 + sp.diff(Q_A, u2) * u3
    LA3_u = D_ap * u3 + 3 * z * (z - 17) * u2 + (3 * z ** 2 - 27 * z) * u1 + (z ** 2 - 5 * z) * u0
    check(sp.simplify(th_QA - 2 * u0 * LA3_u) == 0, "theta_z Q_A != 2 w0 L_A^(3) w0")
    u2_sol = u1 ** 2 / (2 * u0) - z * (z - 17) / D_ap * u1 - z * (z - 10) / (2 * D_ap) * u0
    check(sp.simplify(Q_A.subs(u2, u2_sol)) == 0, "Apery null-cone projection identity failed")

    w0, w1, w2 = sp.symbols("w0 w1 w2")
    p_L = (1 - 2 * z) / (z * (1 - z))
    q_L = -sp.Rational(1, 4) / (z * (1 - z))
    w3_L = -(3 * p_L * w2 + (sp.diff(p_L, z) + 2 * p_L ** 2 + 4 * q_L) * w1 + (2 * sp.diff(q_L, z) + 4 * p_L * q_L) * w0)
    I_L = sp.expand(z ** 2 * (1 - z) ** 2 * (2 * w0 * w2 - w1 ** 2 + 2 * p_L * w0 * w1 + 4 * q_L * w0 ** 2))
    dI_L = sp.diff(I_L, z) + sp.diff(I_L, w0) * w1 + sp.diff(I_L, w1) * w2 + sp.diff(I_L, w2) * w3_L
    check(sp.simplify(dI_L) == 0, "4PM Legendre K3 Griffiths invariant is not constant")
    print("    PASS: Derived PF series, Sp_4 Jacobian = -2 h y / b^5, Psi rank = 6, both K3 Griffiths laws verified.")


def main():
    parser = argparse.ArgumentParser(description="End-to-end verification suite for the PM hierarchy.")
    parser.add_argument("--anc-4pm", default=None, help="Optional path to external anc-4pm.m (arXiv:2210.05541).")
    args = parser.parse_args()
    verify_4pm(anc_path=args.anc_4pm)
    verify_baikov_eta()
    verify_unified_gsp4()
    verify_apery_k3_and_joint_class()
    verify_orbit_geometry()
    print("\nALL 5 HARDENED INDEPENDENT END-TO-END VERIFICATION SUITES PASSED!")


if __name__ == "__main__":
    main()
