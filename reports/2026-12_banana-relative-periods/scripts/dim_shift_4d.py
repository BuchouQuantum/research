"""Exact symbolic derivation and independent numerical verification of the
D = 4 - 2*epsilon dimensional-shift formulas for 3-loop (n=4) and 4-loop (n=5)
equal-mass banana Feynman integrals.

Verifies:
  1. Exact Bessel-IBP reduction of the Hadamard finite-part 4D integrals J_4(t)
     and J_5(t) to the 2D master integrals I_L, theta I_L, ..., theta^{L-1} I_L
     plus rational polynomials in Q[t].
  2. Exact dimensional-regularization difference Delta_n(t, eps) between
     exp(L*gamma_E*eps)*I_L^{(4-2*eps)}(t) and J_n(t), checking all UV pole
     terms (1/eps^L ... 1/eps) and finite local terms P_3(t), P_4(t).
  3. Full-interval positivity of leading coefficients c_2^{(3)}(t) for t > 16
     and c_3^{(4)}(t) for t > 25, plus evaluation at the certified point t = 27.
  4. Independent 50-digit working-precision numerical verification (threshold
     1e-40) of convergent 4D Taylor coefficients [t^k] F_L(t) (L=3, k=3,4;
     L=4, k=4,5) against the exact dimensional-shift formulas using 2D moments.
  5. Symbolic verification of the 3-loop counterexample t = 20, s = -9
     (Proposition prop:t20-counterexample) and the explicit 2-loop X_0(18)
     cut identity A_2(T_2) = (1 + 3u + 3u^2) A_2(T_1), including
     A_2(72/7) = 7 A_2(126).
"""
from __future__ import annotations

import mpmath as mp
import sympy as sp


t, eps = sp.symbols("t eps")
z2, z3, z4 = sp.symbols("zeta2 zeta3 zeta4")


def poly_0F1_series(param, arg, deg: int) -> sp.Expr:
    """Truncated series of {}_0F_1(; param; arg) up to arg^deg."""
    s = sp.Integer(1)
    term = sp.Integer(1)
    for m in range(1, deg + 1):
        term = term * arg / (m * (param + m - 1))
        s += term
    return sp.expand(s)


def boundary_constant(n: int, a: int, j: int) -> sp.Expr:
    """Exact boundary polynomial B_{a,j}(t) in Q[t] for a <= 0 (Section 7)."""
    if a > 0:
        return sp.Integer(0)
    deg = -a
    x = sp.Symbol("x")
    H_vals = [sp.Integer(0)]
    for r in range(1, deg + 1):
        H_vals.append(H_vals[-1] + sp.Rational(1, r))

    f_ser = sum((t * x) ** r / sp.factorial(r) ** 2 for r in range(deg + 1))
    # Regular (w^0) parts of K(x) = -w*I_0 + sum 2 H_r x^r/(r!)^2
    # and R(x) = x K'(x) = -w*x*I_0' + sum (2 r H_r - 1) x^r/(r!)^2
    # Note: K(x) = 2 K_0(2 sqrt(x)) = -w * sum x^r/(r!)^2 + sum 2 H_r x^r/(r!)^2
    #       R(x) = x d/dx K(x) = -w * sum r x^r/(r!)^2 + sum (2 r H_r - 1) x^r/(r!)^2
    K0_ser = sum(2 * H_vals[r] * x ** r / sp.factorial(r) ** 2 for r in range(deg + 1))
    R0_ser = sum((2 * r * H_vals[r] - 1) * x ** r / sp.factorial(r) ** 2 for r in range(deg + 1))

    # Truncated polynomial multiplication modulo x^{deg+1}
    def mul_trunc(p1, p2):
        p = sp.Poly(sp.expand(p1 * p2), x)
        return sum(p.nth(k) * x ** k for k in range(deg + 1))

    prod = f_ser
    for _ in range(n - j):
        prod = mul_trunc(prod, K0_ser)
    for _ in range(j):
        prod = mul_trunc(prod, R0_ser)
    return sp.expand(sp.Poly(prod, x).nth(deg))


def theta_op(expr: sp.Expr, sym_map: dict[tuple[int, int], sp.Symbol]) -> sp.Expr:
    """Apply theta = t d/dt to a Q(t)-linear combination of symbols Y_{a,d} = theta^d X_{a,0}."""
    res = sp.Integer(0)
    expr = sp.expand(expr)
    # Differentiate t explicitly and apply theta to symbols
    # Represent expr as sum c_k(t) * s_k + c_const(t)
    syms = list(sym_map.values())
    poly_part = expr
    for (a, d), s in sym_map.items():
        coeff = expr.coeff(s)
        if coeff != 0:
            poly_part -= coeff * s
            # theta(coeff * s) = t*diff(coeff, t)*s + coeff*theta(s)
            res += t * sp.diff(coeff, t) * s
            if d == 0:
                res += coeff * sym_map[(a, 1)]
            else:
                # theta(theta X_{a,0}) = theta^2 X_{a,0} = t * X_{a+1,0}
                res += coeff * t * sym_map[(a + 1, 0)]
    poly_part = sp.simplify(poly_part)
    res += t * sp.diff(poly_part, t)
    return sp.expand(res)


def derive_J_n(n: int) -> tuple[list[sp.Expr], sp.Expr, sp.Expr]:
    """Derive exact reduction J_n(t) = sum_{j=0}^{n-2} c_j(t) theta^j I_{n-1}(t) + Q_{n-1}(t)
    via the Bessel-IBP recursion of Section 7 in exact rational arithmetic.
    """
    # Symbols Y_{(a, d)} represent theta^d X_{a,0} for d in {0, 1}, a in {1-n, ..., n+3}.
    # Because theta^2 X_{a,0} = t X_{a+1,0}, every theta^m X_{a,0} reduces uniquely to
    # Q[t]-linear combinations of {Y_{(b, 0)}, Y_{(b, 1)}}.
    a_min = 1 - n
    a_max = n + 3
    sym_map: dict[tuple[int, int], sp.Symbol] = {}
    for a in range(a_min, a_max + 1):
        sym_map[(a, 0)] = sp.Symbol(f"Y_{a}_0")
        sym_map[(a, 1)] = sp.Symbol(f"Y_{a}_1")

    # Compute X_{a, j} as Q[t]-linear combinations of sym_map by the IBP recursion:
    #   (n - j) X_{a, j+1} = -(theta + a) X_{a, j} - j X_{a+1, j-1} - B_{a, j}
    X: dict[tuple[int, int], sp.Expr] = {}
    for a in range(a_min, a_max + 1):
        X[(a, 0)] = sym_map[(a, 0)]

    for j in range(n):
        # Need X_{a, j+1} for a up to a_max - j - 1
        for a in range(a_min, a_max - j):
            rhs = -theta_op(X[(a, j)], sym_map) - a * X[(a, j)] - boundary_constant(n, a, j)
            if j >= 1:
                rhs -= j * X[(a + 1, j - 1)]
            X[(a, j + 1)] = sp.expand(rhs / (n - j))

    # Termination relations for a = -k (k = n-1, ..., 1):
    #   E_a := (theta + a) X_{a, n} + n X_{a+1, n-1} + B_{a, n} = 0
    # Together with theta(E_a) = 0, these eliminate Y_{-k, 0} and Y_{-k, 1}
    # recursively from k = n-1 down to k = 1.
    subs_rules: dict[sp.Symbol, sp.Expr] = {}
    for k in range(n - 1, 0, -1):
        a = -k
        E_a = sp.expand(theta_op(X[(a, n)], sym_map) + a * X[(a, n)] + n * X[(a + 1, n - 1)] + boundary_constant(n, a, n))
        dE_a = theta_op(E_a, sym_map)
        # Apply previous eliminations (higher negative indices don't occur here; E_a involves >= a)
        E_a = sp.expand(E_a.xreplace(subs_rules))
        dE_a = sp.expand(dE_a.xreplace(subs_rules))
        u0, u1 = sym_map[(a, 0)], sym_map[(a, 1)]
        sol = sp.solve([E_a, dE_a], [u0, u1], dict=True)
        assert len(sol) == 1, f"Failed to uniquely eliminate a={a}"
        subs_rules[u0] = sp.together(sol[0][u0])
        subs_rules[u1] = sp.together(sol[0][u1])

    # Check that Y_{0, 0} = X_{0, 0} and Y_{0, 1} = theta X_{0, 0} cancel automatically
    # in J_n = ((-1)^n / t) * theta X_{1-n, n} after substituting k = n-1..1.
    J_expr = sp.expand(((-1) ** n / t) * theta_op(X[(1 - n, n)], sym_map))
    # Substitute sequentially from k=n-1 down to 1
    for k in range(n - 1, 0, -1):
        u0, u1 = sym_map[(-k, 0)], sym_map[(-k, 1)]
        J_expr = sp.expand(J_expr.subs({u0: subs_rules[u0], u1: subs_rules[u1]}))

    # Verify Y_{0, 0} and Y_{0, 1} cancel automatically:
    assert J_expr.coeff(sym_map[(0, 0)]) == 0 or sp.simplify(J_expr.coeff(sym_map[(0, 0)])) == 0, (
        f"Unexpected residual Y_{{0,0}}: {sp.simplify(J_expr.coeff(sym_map[(0, 0)]))}"
    )
    assert J_expr.coeff(sym_map[(0, 1)]) == 0 or sp.simplify(J_expr.coeff(sym_map[(0, 1)])) == 0, (
        f"Unexpected residual Y_{{0,1}}: {sp.simplify(J_expr.coeff(sym_map[(0, 1)]))}"
    )

    # Express every Y_{a, d} = theta^d X_{a, 0} for a >= 1 in terms of I_m = theta^m I_{n-1}
    # using Y_{1, 0} = X_{1, 0} = I_{n-1} and theta^2 Y_{a, 0} = t Y_{a+1, 0},
    # i.e., Y_{a+1, 0} = (1/t) theta(Y_{a, 1}).
    I_syms = [sp.Symbol(f"I_d{m}") for m in range(2 * a_max + 4)]

    def theta_I(expr_I: sp.Expr) -> sp.Expr:
        res = sp.Integer(0)
        expr_I = sp.expand(expr_I)
        rem = expr_I
        for m, s in enumerate(I_syms):
            c = expr_I.coeff(s)
            if c != 0:
                rem -= c * s
                res += t * sp.diff(c, t) * s + c * I_syms[m + 1]
        res += t * sp.diff(sp.simplify(rem), t)
        return sp.expand(res)

    pos_map: dict[sp.Symbol, sp.Expr] = {
        sym_map[(1, 0)]: I_syms[0],
        sym_map[(1, 1)]: I_syms[1],
    }
    for a in range(1, a_max):
        # Y_{a+1, 0} = (1/t) theta(Y_{a, 1})
        x_next_0 = sp.together(theta_I(pos_map[sym_map[(a, 1)]]) / t)
        x_next_1 = sp.together(theta_I(x_next_0))
        pos_map[sym_map[(a + 1, 0)]] = x_next_0
        pos_map[sym_map[(a + 1, 1)]] = x_next_1

    # Also derive the exact inhomogeneous Picard-Fuchs equation for I_{n-1} from E_0 = 0:
    E0 = sp.expand(theta_op(X[(0, n)], sym_map) + n * X[(1, n - 1)] + boundary_constant(n, 0, n))
    # Verify E0 has no Y_{0, 0}, Y_{0, 1}
    assert sp.simplify(E0.coeff(sym_map[(0, 0)])) == 0
    assert sp.simplify(E0.coeff(sym_map[(0, 1)])) == 0
    PF_inhom = sp.expand(E0.subs(pos_map))
    # Note: E0 has order n-1 = L in I_syms!
    L = n - 1
    assert sp.simplify(PF_inhom.coeff(I_syms[L])) != 0
    for m in range(L + 1, len(I_syms)):
        assert sp.simplify(PF_inhom.coeff(I_syms[m])) == 0

    # Reduce J_expr using pos_map and PF_inhom = 0 to order <= L-1!
    J_in_I = sp.expand(J_expr.subs(pos_map))
    # Solve PF_inhom = 0 for I_syms[L]
    c_lead = sp.simplify(PF_inhom.coeff(I_syms[L]))
    I_L_rule = sp.together(-(PF_inhom - c_lead * I_syms[L]) / c_lead)

    # Verify Theorem C (Step 3) order bound: J_in_I already has order <= L - 1 without PF division.
    max_m = max((m for m in range(len(I_syms)) if sp.simplify(J_in_I.coeff(I_syms[m])) != 0), default=0)
    assert max_m < L, f"Expected PF-free order < {L}, got {max_m}"
    # Build rules for I_syms[L], I_syms[L+1], ..., I_syms[max_m] (empty once max_m < L)
    higher_rules: dict[sp.Symbol, sp.Expr] = {I_syms[L]: I_L_rule}
    cur_expr = I_L_rule
    for m in range(L + 1, max_m + 1):
        cur_expr = sp.expand(theta_I(cur_expr)).subs({I_syms[L]: I_L_rule})
        cur_expr = sp.together(cur_expr)
        higher_rules[I_syms[m]] = cur_expr

    J_reduced = sp.expand(J_in_I.subs(higher_rules))
    for m in range(L, len(I_syms)):
        assert sp.simplify(J_reduced.coeff(I_syms[m])) == 0

    coeffs = [sp.factor(sp.together(J_reduced.coeff(I_syms[m]))) for m in range(L)]
    poly_term = sp.simplify(J_reduced - sum(coeffs[m] * I_syms[m] for m in range(L)))
    return coeffs, sp.expand(poly_term), sp.expand(PF_inhom)


def derive_Delta_n(n: int) -> sp.Expr:
    """Exact Laurent series of Delta_n(t, eps) through O(eps^0) (Section 7)."""
    L = n - 1
    x = sp.Symbol("x")
    # The prefactor has pole order n - r + 1 and D_{n,r} has pole order at most r - 2,
    # giving total pole order at most (n - r + 1) + (r - 2) = n - 1 = L.
    # Retaining exact rational D_{n,r} and expanding the exponential factor through eps^L
    # captures the complete Laurent expansion through O(eps^0).
    total = sp.Integer(0)
    for r in range(2, n + 1):
        deg = r - 2
        pole_ord = n - r + 1  # max power of 1/eps in prefactor
        # Compute D_{n,r}(t, eps) = [x^deg] {}_0F_1(;2-eps;t x) {}_0F_1(;eps;x)^r {}_0F_1(;2-eps;x)^{n-r}
        # Note {}_0F_1(;eps;x) = 1 + x/eps + x^2/(2 eps(eps+1)) + ... has poles in eps!
        # Wait: let's expand cleanly in x up to deg, keeping exact rational functions in eps!
        f_tx = poly_0F1_series(2 - eps, t * x, deg)
        f_eps = poly_0F1_series(eps, x, deg)
        f_2me = poly_0F1_series(2 - eps, x, deg)

        def mul_x(p1, p2):
            p = sp.Poly(sp.expand(p1 * p2), x)
            return sum(sp.together(p.nth(k)) * x ** k for k in range(deg + 1))

        prod = f_tx
        for _ in range(r):
            prod = mul_x(prod, f_eps)
        for _ in range(n - r):
            prod = mul_x(prod, f_2me)
        D_nr = sp.together(sp.Poly(prod, x).nth(deg))

        # Exp factor: exp(sum_{k=2}^{L} ((r-1 + (-1)^k (n-r))/k) * zeta(k) * eps^k)
        base_zeta = {2: z2, 3: z3, 4: z4}
        zeta_syms = {k: base_zeta.get(k, sp.Symbol(f"zeta{k}")) for k in range(2, L + 1)}
        exp_arg = sum(
            sp.Rational(r - 1 + ((-1) ** k) * (n - r), k) * zeta_syms[k] * eps ** k
            for k in range(2, L + 1)
        )
        # Truncated exp series up to eps^L (since pole order is at most L)
        exp_ser = sp.Integer(1)
        term_e = sp.Integer(1)
        for m in range(1, L + 1):
            term_e = sp.expand(term_e * exp_arg / m)
            # drop terms of degree > L in eps
            term_e = sp.Poly(term_e, eps).as_expr()
            term_e = sum(sp.Poly(term_e, eps).nth(k) * eps ** k for k in range(L + 1))
            exp_ser += term_e

        pref = sp.binomial(n, r) * ((-1) ** (n - r)) / ((r - 1) * eps ** pole_ord * (1 - eps) ** pole_ord)
        # Expand pref * D_nr * exp_ser in Laurent series in eps up to O(eps^1)
        laurent = sp.series(pref * D_nr * exp_ser, eps, 0, 1).removeO()
        total = sp.expand(total + laurent)

    return sp.expand(total)


def verify_numerical_moments(c3, c4):
    """Independent 50-digit working-precision numerical verification (threshold 1e-40)
    of convergent 4D Taylor moments [t^k] F_L(t) against the exact dimensional-shift
    formulas of Theorem thm:dim-shift-formulas.
    """
    mp.mp.dps = 50
    print("\n--- Independent 50-digit Working-Precision Verification (threshold 1e-40) ---")

    def K(x):
        return 2 * mp.besselk(0, 2 * mp.sqrt(x))

    def H(x):
        return 2 * mp.besselk(1, 2 * mp.sqrt(x)) / mp.sqrt(x)

    # 2D Taylor moments: I_L^{(2)}(t) = sum_{m>=0} a_m t^m, a_m = (1/(m!)^2) int_0^inf x^m K(x)^n dx
    # For a rational function c_j(t) = N_j(t) / D_j(t), compute [t^k] sum c_j(t) theta^j I_L(t)
    # where [t^m] theta^j I_L(t) = m^j a_m.
    for L, coeffs, k_list in [(3, c3, [3, 4]), (4, c4, [4, 5])]:
        n = L + 1
        max_m = max(k_list) + 3
        a_2d = []
        for m in range(max_m + 1):
            val = mp.quad(lambda x: (x ** m) * (K(x) ** n), [0, 1, 10, 50, mp.inf])
            a_2d.append(val / (mp.factorial(m) ** 2))

        # Expand each c_j(t) as a Laurent series around t = 0 up to t^{max(k_list)}
        # Note c_j(t) has at worst a 1/t^2 pole, so sum_{j} c_j(t) theta^j I_L(t) has
        # exact Taylor coefficient at t^k for k >= L (above P_L(t) degree L-1!).
        for k in k_list:
            # Direct convergent 4D Taylor coefficient:
            # [t^k] F_L(t) = 1/(k! (k+1)!) * int_0^inf x^{k+1} H(x)^n dx
            direct_4d = mp.quad(lambda x: (x ** (k + 1)) * (H(x) ** n), [0, 1, 10, 50, mp.inf]) / (
                mp.factorial(k) * mp.factorial(k + 1)
            )
            # Reconstructed from 2D moments via dimensional-shift formula:
            recon = mp.mpf(0)
            for j, cj in enumerate(coeffs):
                ser = sp.series(cj, t, 0, k + 3).removeO()
                # Collect powers t^p from p = -2 to k
                for p in range(-2, k + 1):
                    coeff_p = ser.coeff(t, p)
                    m = k - p
                    if coeff_p != 0 and 0 <= m <= max_m:
                        c_mp = mp.mpf(int(coeff_p.p)) / mp.mpf(int(coeff_p.q))
                        recon += c_mp * (m ** j) * a_2d[m]
            rel_err = abs(direct_4d - recon) / abs(direct_4d)
            print(f"  L={L}, [t^{k}] F_{L}: direct_4D = {mp.nstr(direct_4d, 16)}, rel_err = {mp.nstr(rel_err, 4)}")
            assert rel_err < mp.mpf("1e-40"), f"Mismatch at L={L}, k={k}: rel_err={rel_err}"


def verify_three_loop_counterexample():
    """Verify the 3-loop counterexample t=20, s=-9 (Proposition prop:t20-counterexample)."""
    s = sp.Symbol("s")
    y = sp.Function("y")(s)
    # 2-loop homogeneous equation: d/ds [s(s-1)(s-9) y'(s)] + (s-3) y(s) = 0
    eq2 = sp.diff(s * (s - 1) * (s - 9) * sp.diff(y, s), s) + (s - 3) * y
    y2_rule = sp.solve(eq2, sp.diff(y, s, 2))[0]
    y3_rule = sp.simplify(sp.diff(y2_rule, s).subs(sp.diff(y, s, 2), y2_rule))

    # t(s) = 10 - s - 9/s, so theta_t = t * d/dt = (t / (dt/ds)) * d/ds
    t_s = 10 - s - sp.Rational(9, 1) / s
    dt_ds = sp.diff(t_s, s)

    def th_t(expr):
        return sp.together((t_s / dt_ds) * sp.diff(expr, s))

    f0 = -s * y ** 2
    f1 = th_t(f0)
    f2 = th_t(f1)
    f3 = th_t(f2)
    # L_3 = ((t-16)(t-4)/t) theta^3 + 3(t-10) theta^2 + 3(t-6) theta + (t-4)
    L3_f = (
        ((t_s - 16) * (t_s - 4) / t_s) * f3
        + 3 * (t_s - 10) * f2
        + 3 * (t_s - 6) * f1
        + (t_s - 4) * f0
    )
    L3_reduced = sp.simplify(
        L3_f.subs(sp.diff(y, s, 3), y3_rule).subs(sp.diff(y, s, 2), y2_rule)
    )
    assert L3_reduced == 0, f"L_3[-s y(s)^2] != 0: {L3_reduced}"

    # Check j(-9) and t(-9)
    j_s = (s ** 4 - 12 * s ** 3 + 30 * s ** 2 - 12 * s + 9) ** 3 / (s ** 2 * (s - 1) ** 3 * (s - 9))
    t_val = t_s.subs(s, -9)
    j_val = j_s.subs(s, -9)
    assert t_val == 20
    assert j_val == sp.Rational(488095744, 125)
    print("\n--- 3-Loop Counterexample Verification ---")
    print(f"  L_3[-s * y(s)^2] == 0 identically under t = 10 - s - 9/s: PASS")
    print(f"  At s = -9: t = {t_val}, j(-9) = {j_val} (non-integer => non-CM): PASS")


def verify_two_loop_x0_18_identity():
    """Verify the explicit 2-loop X_0(18) cut identity A_2(T_2) = D * A_2(T_1)
    for D = 1 + 3u + 3u^2, T_1 = 9(1+u)D, T_2 = 9(1+u)^3/D (Section 6),
    both symbolically via the 2-loop ODE and numerically at u = 1: A_2(72/7) = 7 A_2(126).
    """
    u = sp.Symbol("u", positive=True)
    D = 1 + 3 * u + 3 * u ** 2
    T1 = 9 * (1 + u) * D
    T2 = 9 * (1 + u) ** 3 / D

    def b_poly(T):
        return T * (T - 1) * (T - 9)

    R1 = sp.together(b_poly(T1) / sp.diff(T1, u))
    R2 = sp.together(b_poly(T2) / sp.diff(T2, u))
    S1 = sp.together((T1 - 3) * sp.diff(T1, u))
    S2 = sp.together((T2 - 3) * sp.diff(T2, u))

    assert sp.simplify(R1 - 3 * D ** 2 * R2) == 0
    assert sp.simplify(S1 - 3 * D * (sp.diff(R2 * sp.diff(D, u), u) + S2 * D)) == 0
    # Exact algebraic factorizations showing T_1 > T_2 > 9 for all u > 0:
    #   T_2 - 9 = 9 u^3 / D,  T_1 - T_2 = 9 u (1+u)(4 + 14 u + 18 u^2 + 9 u^3) / D
    assert sp.simplify(T2 - 9 - 9 * u ** 3 / D) == 0
    assert sp.simplify(T1 - T2 - 9 * u * (1 + u) * (4 + 14 * u + 18 * u ** 2 + 9 * u ** 3) / D) == 0
    assert T1.subs(u, 1) == 126 and T2.subs(u, 1) == sp.Rational(72, 7) and D.subs(u, 1) == 7

    # Independent high-precision numerical check at u = 1 using the exact elliptic integral
    # representation of the 2-loop cut period A_2(t) = 2 * K(k) / ... via direct 1D coarea:
    # For Phi_3(u1, u2) = 3 + 2 cosh(u1) + 2 cosh(u2) + 2 cosh(u1 - u2), setting s = u1 + u2,
    # d = u1 - u2 gives Phi_3 = 3 + 4 cosh(s/2) cosh(d/2) + 2 cosh(d) = t, solving for cosh(s/2) >= 1:
    # A_2(t) = int_{-d_max}^{d_max} 2 / sqrt((t - 3 - 2 cosh d)^2 - 16 cosh^2(d/2)) dd,
    # where (t - 3 - 2 cosh d) = 4 cosh(d/2) at d = d_max => cosh(d_max/2) = (sqrt(t) - 1)/2.
    mp.mp.dps = 40

    def A2_num(t_val):
        # Substitute y = cosh(d/2) in [1, y_max], dy = (1/2) sinh(d/2) dd = (1/2) sqrt(y^2 - 1) dd,
        # 2 cosh d = 4 y^2 - 2, so t - 3 - 2 cosh d = t - 1 - 4 y^2 = (sqrt(t)+1)^2 - ... wait:
        # factor (t - 1 - 4 y^2)^2 - 16 y^2 = (4 y^2 + 4 y + 1 - t)(4 y^2 - 4 y + 1 - t)
        # = ((2y+1)^2 - t)((2y-1)^2 - t) = (t - (2y+1)^2)(t - (2y-1)^2).
        # Let r = sqrt(t) > 3; y ranges in [1, (r - 1)/2].
        # Integral = 4 * int_1^{(r-1)/2} 2 dy / sqrt((y^2 - 1)((r - 1 - 2y)(r + 1 + 2y)(r + 1 - 2y)(r - 1 + 2y)))
        #Wait: exact Jacobian: s = u1 + u2, d = u1 - u2 => du1 du2 = (1/2) ds dd;
        # |dPhi/ds| = 2 |sinh(s/2)| cosh(d/2) = 2 cosh(d/2) sqrt(cosh^2(s/2) - 1)
        # = (1/2) sqrt((t - 3 - 2 cosh d)^2 - 16 cosh^2(d/2)).
        # Two signs of s give factor 2, times (1/2) Jacobian = 1, and evenness in d gives factor 2:
        # A_2(t) = 2 * int_0^{d_max} dd / ((1/2) sqrt(...)) = 4 * int_0^{d_max} dd / sqrt(...).
        # With y = cosh(d/2), dd = 2 dy / sqrt(y^2 - 1), so A_2(t) = 8 * int_1^{(r-1)/2} dy / sqrt((y^2-1)(t-(2y+1)^2)(t-(2y-1)^2)).
        # Change variable y = 1 + ((r-3)/2) sin^2(phi) to eliminate both endpoint square-root singularities!
        r = mp.sqrt(t_val)
        a = (r - 3) / 2
        def integrand(phi):
            s2 = mp.sin(phi) ** 2
            c2 = mp.cos(phi) ** 2
            y = 1 + a * s2
            # y - 1 = a s2; (r-1)/2 - y = a c2; dy = 2 a sin cos dphi
            # (t - (2y+1)^2) = (r - 2y - 1)(r + 2y + 1) = 2 a c2 * (r + 2y + 1)
            denom = mp.sqrt((y + 1) * 2 * (r + 2 * y + 1) * (t_val - (2 * y - 1) ** 2))
            return 16 / denom
        return mp.quad(integrand, [0, mp.pi / 2])

    lhs = A2_num(mp.mpf(72) / 7)
    rhs = 7 * A2_num(mp.mpf(126))
    rel = abs(lhs - rhs) / abs(lhs)
    assert rel < mp.mpf("1e-35"), f"A_2(72/7) vs 7*A_2(126) mismatch: {rel}"
    print("\n--- 2-Loop X_0(18) Cut Identity Verification ---")
    print("  R_1 = 3 D^2 R_2 and S_1 = 3 D ((R_2 D')' + S_2 D) identically: PASS")
    print(f"  A_2(72/7) = {mp.nstr(lhs, 18)}, 7*A_2(126) = {mp.nstr(rhs, 18)}, rel_err = {mp.nstr(rel, 4)}: PASS")


def main():
    print("=== 3-Loop (L=3, n=4) Exact Dimensional-Shift Derivation ===")
    c3, Q3, PF3 = derive_J_n(4)
    exp_c3 = [
        (t ** 3 + 6 * t ** 2 - 72 * t - 256) / 288,
        (t - 1) * (t ** 2 + 16 * t - 320) / 144,
        (t - 16) * (t - 4) * (t ** 2 + 40 * t + 64) / (288 * t),
    ]
    exp_Q3 = (5 * t ** 2 + 57 * t - 111) / 18
    for idx, (got, exp) in enumerate(zip(c3, exp_c3)):
        assert sp.simplify(got - exp) == 0, f"c3[{idx}] mismatch: {got} vs {exp}"
        print(f"  c3[{idx}](t) = {got}  [MATCH]")
    assert sp.simplify(Q3 - exp_Q3) == 0, f"Q3 mismatch: {Q3} vs {exp_Q3}"
    print(f"  Q3(t)    = {Q3}  [MATCH]")

    Delta3 = derive_Delta_n(4)
    P3_got = sp.expand(Q3 + Delta3.coeff(eps, 0))
    P3_exp = sp.Rational(71, 216) * t ** 2 + (sp.Rational(1, 12) - z2 / 2) * t + sp.Rational(113, 4) + sp.Rational(23, 2) * z2 - 2 * z3
    assert sp.simplify(P3_got - P3_exp) == 0, f"P3 mismatch: {P3_got} vs {P3_exp}"
    poles3_exp = (
        2 / eps ** 3
        + (sp.Rational(23, 3) - t / 3) / eps ** 2
        + (t ** 2 / 36 - sp.Rational(3, 2) * t + sp.Rational(35, 2) + 3 * z2) / eps
    )
    poles3_got = sp.expand(Delta3 - Delta3.coeff(eps, 0))
    assert sp.simplify(poles3_got - poles3_exp) == 0, f"Poles3 mismatch: {poles3_got} vs {poles3_exp}"
    print(f"  P3(t)    = {P3_got}  [MATCH]")
    print(f"  Poles3   = {poles3_got}  [MATCH]")

    print("\n=== 4-Loop (L=4, n=5) Exact Dimensional-Shift Derivation ===")
    c4, Q4, PF4 = derive_J_n(5)
    exp_c4 = [
        (t ** 4 + 72 * t ** 3 + 1260 * t ** 2 - 25060 * t - 465) / 17280,
        (t - 1) * (t ** 4 + 90 * t ** 3 + 730 * t ** 2 - 25710 * t - 27815) / (5760 * t),
        (3 * t ** 6 + 310 * t ** 5 + 219 * t ** 4 - 132600 * t ** 3 + 178625 * t ** 2 + 524250 * t + 887625) / (17280 * t ** 2),
        (t - 25) * (t - 9) * (t - 1) * (t ** 3 + 145 * t ** 2 + 3505 * t + 3945) / (17280 * t ** 2),
    ]
    exp_Q4 = (47 * t ** 3 + 2480 * t ** 2 + 43170 * t - 37520) / 1728
    for idx, (got, exp) in enumerate(zip(c4, exp_c4)):
        assert sp.simplify(got - exp) == 0, f"c4[{idx}] mismatch: {got} vs {exp}"
        print(f"  c4[{idx}](t) = {got}  [MATCH]")
    assert sp.simplify(Q4 - exp_Q4) == 0, f"Q4 mismatch: {Q4} vs {exp_Q4}"
    print(f"  Q4(t)    = {Q4}  [MATCH]")

    Delta4 = derive_Delta_n(5)
    # Use Euler's identity zeta(2)^2 = (5/2) * zeta(4)
    P4_got = sp.expand((Q4 + Delta4.coeff(eps, 0)).subs(z2 ** 2, sp.Rational(5, 2) * z4))
    P4_exp = (
        sp.Rational(71, 2304) * t ** 3
        + (sp.Rational(4975, 5184) - sp.Rational(5, 72) * z2) * t ** 2
        + (sp.Rational(22805, 576) + sp.Rational(35, 8) * z2 - sp.Rational(5, 9) * z3) * t
        - sp.Rational(790625, 5184)
        - sp.Rational(4565, 72) * z2
        + sp.Rational(140, 9) * z3
        - 15 * z4
    )
    assert sp.simplify(P4_got - P4_exp) == 0, f"P4 mismatch: {P4_got} vs {P4_exp}"
    poles4_exp = (
        -sp.Rational(5, 2) / eps ** 4
        + (sp.Rational(5, 12) * t - sp.Rational(35, 3)) / eps ** 3
        + (-sp.Rational(5, 144) * t ** 2 + sp.Rational(35, 16) * t - 5 * z2 - sp.Rational(4565, 144)) / eps ** 2
        + (
            t ** 3 / 576
            - sp.Rational(175, 864) * t ** 2
            + (sp.Rational(5, 6) * z2 + sp.Rational(605, 96)) * t
            - sp.Rational(70, 3) * z2
            + sp.Rational(10, 3) * z3
            - sp.Rational(58345, 864)
        ) / eps
    )
    poles4_got = sp.expand(Delta4 - Delta4.coeff(eps, 0))
    assert sp.simplify(poles4_got - poles4_exp) == 0, f"Poles4 mismatch: {poles4_got} vs {poles4_exp}"
    print(f"  P4(t)    = {P4_got}  [MATCH]")
    print(f"  Poles4   = {poles4_got}  [MATCH]")

    # Check full-interval positivity of leading coefficients c_2^{(3)}(t) for t > 16
    # and c_3^{(4)}(t) for t > 25 by shifting to h = t - threshold > 0, dividing out h,
    # and verifying strictly positive polynomial coefficients in h:
    h = sp.Symbol("h", positive=True)
    num_c2_3 = sp.Poly(sp.expand(sp.numer(sp.together(c3[2].subs(t, 16 + h) / h))), h)
    assert all(coeff > 0 for coeff in num_c2_3.all_coeffs()), "c_2^{(3)}(16+h)/h not manifestly positive"
    num_c3_4 = sp.Poly(sp.expand(sp.numer(sp.together(c4[3].subs(t, 25 + h) / h))), h)
    assert all(coeff > 0 for coeff in num_c3_4.all_coeffs()), "c_3^{(4)}(25+h)/h not manifestly positive"
    print("  Full-interval positivity c_2^{(3)}(t) > 0 (t > 16) and c_3^{(4)}(t) > 0 (t > 25): PASS")

    # Check exact value at certified point t = 27
    c4_at_27 = [c.subs(t, 27) for c in c4]
    assert c4_at_27[3] > 0
    print(f"  At certified t=27: c4(27) = {c4_at_27} (c_3(27) > 0: PASS)")

    verify_numerical_moments(c3, c4)
    verify_three_loop_counterexample()
    verify_two_loop_x0_18_identity()
    print("\nALL 4D DIMENSIONAL-SHIFT & COUNTEREXAMPLE CHECKS PASSED!")


if __name__ == "__main__":
    main()
