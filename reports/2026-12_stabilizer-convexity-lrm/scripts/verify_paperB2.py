r"""Offline finite checks for Paper B2 (Local Stabilizer Convexity Rigidity and the Long-Range Magic Boundary).

Run: python3 -W error -I -S -B scripts/verify_paperB2.py

Python 3.9+ standard library only (zero third-party dependencies, zero external data files).
Exact rational/combinatorial arithmetic and fixed-seed numerical linear algebra (with explicit
convergence checks) verify 6 independent groups:
  1. Theorem 1 radius-2 containment (K2=5, C5 ball=5>b=4), 12-qubit 3-dimensional ground-space
     stabilizer direct-sum benchmark (exact 4096-basis check confirming dim=3 + cancelling-term
     multi-sector check), Lemma A.1 Eq. (A1) scaling, Lemma A.2(a) S^2 spherical-cap gap (1/M_1) on
     STAB_1^pure and Lemma A.2(b) single-exponential discrete-overlap bound 1/(32*d+8*sqrt(d)+1)
     (exhaustive m=1,2 & Clifford-orbit m=3 overlaps, certified projective lower bounds on m=1,2,3
     blocks, and non-vacuous rank(T)=2>rank(S)=1 good/bad split + Holder chain), explicit mu_P=0
     boundary check, non-vacuous Proposition 1 linear 6*eps_ref stability check + 300 randomized
     1-3q rank-1 & rank-2 projector/mixture checks, and 3-qubit CCZ triangle cross-check (1080).
  2. Non-degenerate m-centered HJW steering (<F_cen>=0.2, shifted m), Uhlmann-aligned Theorem 2
     indicator steering F=2N_+-I & 3-outcome joint Hellinger linear bound Eq. (B2) with tightened
     constant (4+6*sqrt(2)) across 400 purifications (seeds 2028 & 297, closed-form thin-QR + 2x2
     polar-factor Uhlmann alignment cross-checked against cancellation-free Cauchy-Binet fidelity
     incl. rank-1/2 & tiny-det stress cases, m=1, e_loc>1/2, and label-swap 0<->1 Eq. (B2) control), Parseval l1
     bound (<= 2^w J), and all 64 Pauli multipliers of a nonmaximal 3-qubit L^perp twirl.
  3. Mechanism verification on the n=6 perturbed 1D cluster model (actual L^perp twirl matrix
     sigma_n), exact-degenerate (Delta_b=0) and quasi-degenerate band (Delta_b>0) Gaussian filter
     quadrature on the 3-qubit XXX Heisenberg chain (mechanism test P=ZII) with eigenspace-grouped
     a_E, explicit R_band identity Eq. (B9), hard non-vacuity assertions, and small-field toric code
     Theorem 2 window check (O(R*lam) & (4+6*sqrt(2)) at R=1000, lam=1e-7 => 40*B_R < 0.236 < 0.5).
  4. Solvable matching-perturbed 2D toric code on a 2x2 torus (n=8): full 256-dimensional spectrum
     across all 8 plaquette sectors, explicit U(-theta) mapping & star-syndrome orthogonality overlap
     cos^2(theta/2) across all 4 sectors + logical-|T> & exact Hamiltonian-Pauli detection (delta_b=0),
     q_R <= (2R+3)^2 (5 support types) & diamond-subset lower bound m_R >= 2M^2+2M+1 >= floor((R+1)/2)^2
     on L=30 torus (R=1..5) + L=2,R=1 logical-|T> no-wrap boundary witness, collective coherent dual
     witness W (full 2^m spectrum & all 6/60/1080 pure stabilizers, m=1,2,3), and exhaustive
     stabilizer-fidelity multiplicativity on |theta>^{otimes m} (m=1,2,3: 6/60/1080).
  5. Corollary 1 exact optimal constant c_* = 2/(3 ln(4/3)) with exact 4-qubit saturation witness
     |Psi_{1/2}> (and curve |Psi_p>), non-vacuous jointly linear bound & 480 complex purification
     checks, Corollary 2(a) flat-spectrum + anti-flatness + m=3,4 tightness counterexample
     rho=(I+U)/2^m, Corollary 2(b) |X|-independent adaptive Helstrom DPI checks (Eq. (12b) on 48
     buffer states incl. p'_s=0; Eq. (12c) eps_R=0 Holevo + per-term Pinsker with support checks on
     21 states + E=empty), and 1D critical TFIM (n=8,10,12) monotone I_R, W_01 & direct RoM > 4/pi.
  6. Proposition 3 random-code counting bound (E1) first passing sizes (k0=1..6), full [[5,1,3]]
     distance-3 purity + T_0-commuting generator/logical basis certifying exact Eq. (14) equality +
     T-conjugation check, and 7-qubit (N=5 designated outputs > 2^h=4, plus 2 discarded ancillas)
     depth-2 circuit simulation verifying Var(F) <= sum_i ||(I-P_i)F|Omega>||^2 <= sum_i s_i^2 <= N*2^{2h}.
"""
from collections import Counter
import cmath
from fractions import Fraction as F
from itertools import combinations, product
from math import atan, comb, cos, erf, exp, floor, log, pi, sin, sqrt
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

I = (0, 0, 0)
IM = (1, 0, 0)


def popcount(x):
    return bin(x).count("1")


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


def syndrome(p, checks):
    return sum(anti(p, a) << i for i, a in enumerate(checks))


def dot(u, v):
    return sum(a.conjugate() * b for a, b in zip(u, v))


def mat_vec(A, v):
    return [sum(a * b for a, b in zip(row, v)) for row in A]


def mat_mul(A, B):
    n, m, k = len(A), len(B[0]), len(B)
    return [[sum(A[i][r] * B[r][j] for r in range(k)) for j in range(m)] for i in range(n)]


def mat_add_scaled(A, B, scale):
    for rowA, rowB in zip(A, B):
        for j in range(len(rowA)):
            rowA[j] += scale * rowB[j]


def jacobi_symmetric(A, tol=1e-13, max_sweeps=80):
    """Real symmetric eigensolver returning (sorted_evals, evecs_as_columns) with convergence check."""
    n = len(A)
    M = [list(row) for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    converged = False
    for _ in range(max_sweeps):
        off = sum(M[p][q] * M[p][q] for p in range(n) for q in range(p + 1, n))
        if off < tol * tol:
            converged = True
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = M[p][q]
                if abs(apq) < 1e-15:
                    continue
                app, aqq = M[p][p], M[q][q]
                tau = (aqq - app) / (2.0 * apq)
                t = (1.0 / (tau + sqrt(1.0 + tau * tau))) if tau >= 0 else (-1.0 / (-tau + sqrt(1.0 + tau * tau)))
                c = 1.0 / sqrt(1.0 + t * t)
                s = t * c
                M[p][p] = app - t * apq
                M[q][q] = aqq + t * apq
                M[p][q] = M[q][p] = 0.0
                for r in range(n):
                    if r != p and r != q:
                        mrp, mrq = M[r][p], M[r][q]
                        M[r][p] = M[p][r] = c * mrp - s * mrq
                        M[r][q] = M[q][r] = s * mrp + c * mrq
                for r in range(n):
                    vrp, vrq = V[r][p], V[r][q]
                    V[r][p] = c * vrp - s * vrq
                    V[r][q] = s * vrp + c * vrq
    if not converged:
        off = sum(M[p][q] * M[p][q] for p in range(n) for q in range(p + 1, n))
        assert off < tol * tol, f"jacobi_symmetric did not converge: off={off}"
    evals = [M[i][i] for i in range(n)]
    order = sorted(range(n), key=lambda i: evals[i])
    return [evals[i] for i in order], [[V[r][i] for i in order] for r in range(n)]


def jacobi_hermitian(A, tol=1e-13, max_sweeps=100):
    """Complex Hermitian eigensolver returning (sorted_real_evals, evecs_as_columns) with convergence check."""
    n = len(A)
    M = [[complex(A[i][j]) for j in range(n)] for i in range(n)]
    V = [[1 + 0j if i == j else 0j for j in range(n)] for i in range(n)]
    converged = False
    for _ in range(max_sweeps):
        off = sum(abs(M[p][q]) ** 2 for p in range(n) for q in range(p + 1, n))
        if off < tol * tol:
            converged = True
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = M[p][q]
                mag = abs(apq)
                if mag < 1e-15:
                    continue
                phase = apq / mag
                app, aqq = M[p][p].real, M[q][q].real
                tau = (aqq - app) / (2.0 * mag)
                t = (1.0 / (tau + sqrt(1.0 + tau * tau))) if tau >= 0 else (-1.0 / (-tau + sqrt(1.0 + tau * tau)))
                c = 1.0 / sqrt(1.0 + t * t)
                s = t * c
                sp, spc = s * phase, s * phase.conjugate()
                M[p][p] = complex(app - t * mag, 0.0)
                M[q][q] = complex(aqq + t * mag, 0.0)
                M[p][q] = M[q][p] = 0j
                for r in range(n):
                    if r != p and r != q:
                        mrp, mrq = M[r][p], M[r][q]
                        nrp = c * mrp - spc * mrq
                        nrq = sp * mrp + c * mrq
                        M[r][p] = nrp
                        M[p][r] = nrp.conjugate()
                        M[r][q] = nrq
                        M[q][r] = nrq.conjugate()
                for r in range(n):
                    vrp, vrq = V[r][p], V[r][q]
                    V[r][p] = c * vrp - spc * vrq
                    V[r][q] = sp * vrp + c * vrq
    if not converged:
        off = sum(abs(M[p][q]) ** 2 for p in range(n) for q in range(p + 1, n))
        assert off < tol * tol, f"jacobi_hermitian did not converge: off={off}"
    evals = [M[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda i: evals[i])
    return [evals[i] for i in order], [[V[r][i] for i in order] for r in range(n)]


def pauli_matrix_real(x_mask, z_mask, n):
    """Real matrix for Hermitian Pauli X^x Z^z with even popcount(x & z)."""
    dim = 1 << n
    assert popcount(x_mask & z_mask) % 2 == 0
    sgn_global = -1.0 if (popcount(x_mask & z_mask) // 2) % 2 else 1.0
    M = [[0.0] * dim for _ in range(dim)]
    for col in range(dim):
        row = col ^ x_mask
        M[row][col] = -sgn_global if (popcount(col & z_mask) % 2) else sgn_global
    return M


def pauli_matrix_complex(pauli_str):
    """Exact complex matrix for Hermitian Pauli string (qubit 0 is LSB)."""
    n = len(pauli_str)
    dim = 1 << n
    single = {
        "I": ((1, 0), (0, 1)),
        "X": ((0, 1), (1, 0)),
        "Y": ((0, -1j), (1j, 0)),
        "Z": ((1, 0), (0, -1)),
    }
    M = [[0j] * dim for _ in range(dim)]
    for col in range(dim):
        row = 0
        amp = 1 + 0j
        for q, ch in enumerate(pauli_str):
            bit = (col >> q) & 1
            rbit = bit if ch in ("I", "Z") else (bit ^ 1)
            amp *= single[ch][rbit][bit]
            row |= (rbit << q)
        M[row][col] = amp
    return M


def reduced_dm(psi, n, keep):
    """Exact reduced density matrix on sorted qubit subset `keep` (real or complex statevector)."""
    keep = list(keep)
    comp = [q for q in range(n) if q not in keep]
    dk, dc = 1 << len(keep), 1 << len(comp)
    is_cplx = any(isinstance(a, complex) for a in psi)
    rho = [[0j if is_cplx else 0.0] * dk for _ in range(dk)]
    keep_masks = [sum((1 << q) for b, q in enumerate(keep) if (a >> b) & 1) for a in range(dk)]
    comp_masks = [sum((1 << q) for b, q in enumerate(comp) if (b_int >> b) & 1) for b_int in range(dc)]
    for bm in comp_masks:
        vals = [psi[km | bm] for km in keep_masks]
        for i, vi in enumerate(vals):
            if vi:
                row = rho[i]
                for j, vj in enumerate(vals):
                    row[j] += vi * (vj.conjugate() if is_cplx else vj)
    return rho


def vn_entropy(rho):
    if any(isinstance(x, complex) for row in rho for x in row):
        evals, _ = jacobi_hermitian(rho)
    else:
        evals, _ = jacobi_symmetric(rho)
    return -sum(lam * log(lam) for lam in evals if lam > 1e-15)


def trace_norm_sym(A):
    evals, _ = jacobi_symmetric(A)
    return sum(abs(x) for x in evals)


def trace_dist_herm(A, B):
    diff = [[A[i][j] - B[i][j] for j in range(len(A))] for i in range(len(A))]
    evals, _ = jacobi_hermitian(diff)
    return 0.5 * sum(abs(x) for x in evals)


def uhlmann_fidelity_sym(rho, sigma):
    evals, evecs = jacobi_symmetric(rho)
    d = len(rho)
    sq = [[0.0] * d for _ in range(d)]
    for k in range(d):
        if evals[k] > 1e-15:
            s = sqrt(evals[k])
            for i in range(d):
                vi = evecs[i][k] * s
                for j in range(d):
                    sq[i][j] += vi * evecs[j][k]
    tmp = [[sum(sq[i][k] * sigma[k][j] for k in range(d)) for j in range(d)] for i in range(d)]
    M = [[sum(tmp[i][k] * sq[k][j] for k in range(d)) for j in range(d)] for i in range(d)]
    for i in range(d):
        for j in range(i + 1, d):
            avg = 0.5 * (M[i][j] + M[j][i])
            M[i][j] = M[j][i] = avg
    mevals, _ = jacobi_symmetric(M)
    return sum(sqrt(max(0.0, x)) for x in mevals)


def uhlmann_fidelity_herm(rho, sigma):
    evals, evecs = jacobi_hermitian(rho)
    d = len(rho)
    sq = [[0j] * d for _ in range(d)]
    for k in range(d):
        if evals[k] > 1e-15:
            s = sqrt(evals[k])
            for i in range(d):
                vi = evecs[i][k] * s
                for j in range(d):
                    sq[i][j] += vi * evecs[j][k].conjugate()
    tmp = mat_mul(sq, sigma)
    M = mat_mul(tmp, sq)
    for i in range(d):
        M[i][i] = complex(M[i][i].real, 0.0)
        for j in range(i + 1, d):
            avg = 0.5 * (M[i][j] + M[j][i].conjugate())
            M[i][j] = avg
            M[j][i] = avg.conjugate()
    mevals, _ = jacobi_hermitian(M)
    return sum(sqrt(max(0.0, x)) for x in mevals)


_STAB_CACHE = {}


def pure_stab_states(n):
    """Stack-based DFS generation of all pure n-qubit stabilizer states (n=1: 6, n=2: 60, n=3: 1080)."""
    if n in _STAB_CACHE:
        return _STAB_CACHE[n]
    dim = 1 << n

    def canon(vec):
        for a in vec:
            if abs(a) > 1e-9:
                ph = a / abs(a)
                break
        return tuple((round((x / ph).real, 6), round((x / ph).imag, 6)) for x in vec)

    def apply_H(vec, q):
        out = [0j] * dim
        inv = 1.0 / sqrt(2.0)
        bit = 1 << q
        for x in range(dim):
            if (x & bit) == 0:
                a, b = vec[x], vec[x | bit]
                out[x] = (a + b) * inv
                out[x | bit] = (a - b) * inv
        return out

    def apply_S(vec, q):
        bit = 1 << q
        return [vec[x] * (1j if (x & bit) else 1.0) for x in range(dim)]

    def apply_CNOT(vec, c, t):
        cbit, tbit = 1 << c, 1 << t
        out = [0j] * dim
        for x in range(dim):
            out[x ^ tbit if (x & cbit) else x] = vec[x]
        return out

    start = [1 + 0j] + [0j] * (dim - 1)
    seen = {canon(start): start}
    stack = [start]
    while stack:
        v = stack.pop()
        for q in range(n):
            for w in (apply_H(v, q), apply_S(v, q)):
                key = canon(w)
                if key not in seen:
                    seen[key] = w
                    stack.append(w)
        for c in range(n):
            for t in range(n):
                if c != t:
                    w = apply_CNOT(v, c, t)
                    key = canon(w)
                    if key not in seen:
                        seen[key] = w
                        stack.append(w)
    res = list(seen.values())
    expected = 1 << n
    for j in range(1, n + 1):
        expected *= (1 << j) + 1
    assert len(res) == expected
    _STAB_CACHE[n] = res
    return res


def commuting_radius2_and_stability():
    """Group 1: Verify Theorem 1 (radius-2 containment K2=5, C5 ball=5>b=4, 12-qubit 3-dimensional
    ground-space stabilizer direct-sum witness), Lemma A.1 Eq. (A1) scaling, Lemma A.2(a) S^2
    spherical-cap gap (1/M_1) & Lemma A.2(b) single-exponential discrete-overlap bound
    1/(32*d+8*sqrt(d)+1) on m=1,2,3 blocks, explicit mu_P=0 boundary check, non-vacuous Proposition 1
    linear 6*eps stability bound (via spectral projector T), and 3-qubit CCZ triangle witness."""
    # 1. Exact radius-2 pair-subset containment on 1D chain (w=2, D=2)
    n_chain = 6
    terms = [(i, i + 1) for i in range(n_chain - 1)]

    def B_of(supp):
        base = set(supp)
        out = set(supp)
        for t in terms:
            if base & set(t):
                out |= set(t)
        return out

    suppP = {1, 2}
    BP = B_of(suppP)        # {0, 1, 2, 3}
    suppP2 = {3, 4}         # meets BP at x=3 via a1=(2,3), u1=2 in suppP
    assert BP == {0, 1, 2, 3} and (BP & suppP2) == {3}
    B_pair = BP | suppP2    # {0, 1, 2, 3, 4}
    w, D = 2, 2
    b = w + w * (w - 1) * (D - 1)
    K2 = 2 * w - 1 + w * (w - 1) * (D - 1)
    assert len(BP) == b == 4 and len(B_pair) == K2 == 5
    assert max(abs(2 - q) for q in B_pair) == 2
    assert all(not B_pair.issubset({q for q in range(n_chain) if abs(c - q) <= 1}) for c in range(n_chain))
    assert (BP & {4, 5}) == set()
    c5_ball_r2 = {q for q in range(5) if min((q - 0) % 5, (0 - q) % 5) <= 2}
    assert len(c5_ball_r2) == 5 > b == 4

    # 2. 12-qubit 3-dimensional ground-space stabilizer-code direct-sum benchmark (two 6-qubit Ising chains
    #    coupled by h_{5,6} = |11><11|_{5,6}): compute exact kernel over all 4096 Z-basis states
    #    (dim ker(H_12) = 3, not a power of 2 -> genuinely a direct sum of three 1D stabilizer codes!),
    #    plus explicit cancelling-term multi-sector check H'_12 = H_12 + Z_0 - Z_0 (splitting into
    #    two orthogonal joint energy sectors of dims 2 and 1), and verify radius-2 decoherence!
    gs_states = []
    for x in range(1 << 12):
        bits = [(x >> q) & 1 for q in range(12)]
        e_val = (
            sum(1 for i in range(5) if bits[i] != bits[i + 1])
            + sum(1 for i in range(6, 11) if bits[i] != bits[i + 1])
            + (1 if (bits[5] == 1 and bits[6] == 1) else 0)
        )
        if e_val == 0:
            gs_states.append(tuple(bits))
    assert len(gs_states) == 3
    # Cancelling-term multi-sector check (h_a includes +Z_0 and -Z_0, raising term-index degree to D=3, K_2=7):
    # joint sectors have Z_0 = +1 (dim 2) and -1 (dim 1), and all 12 radius-2 balls still decohere all coherences.
    sec_pos = [st for st in gs_states if st[0] == 0]
    sec_neg = [st for st in gs_states if st[0] == 1]
    assert len(sec_pos) == 2 and len(sec_neg) == 1
    for center in range(12):
        ball = [q for q in range(12) if abs(q - center) <= 2]
        comp = [q for q in range(12) if q not in ball]
        comp_sigs = {tuple(st[q] for q in comp) for st in gs_states}
        assert len(comp_sigs) == 3

    # 3. Lemma A.1 Eq. (A1) matrix-element scaling (qubit 0 is LSB: u=|00>, v=|10>)
    for t in (0.5, 0.1, 0.01):
        psi_t = [1.0 / sqrt(1 + t * t), t / sqrt(1 + t * t), 0.0, 0.0]
        rho0 = reduced_dm(psi_t, 2, [0])
        assert abs(rho0[1][1] - (t * t) / (1 + t * t)) < 1e-14
        assert abs(rho0[0][1] - t / (1 + t * t)) < 1e-14

    # 4. Lemma A.2 S^2 spherical-cap directional gap (1/M) on STAB_1^pure (M_1=6, A_1=X, A_2=Y, A_3=Z)
    stabs1 = pure_stab_states(1)
    X1, Y1, Z1 = pauli_matrix_complex("X"), pauli_matrix_complex("Y"), pauli_matrix_complex("Z")
    inv3 = 1.0 / sqrt(3.0)
    L_star = [[0j, 0j], [0j, 0j]]
    mat_add_scaled(L_star, X1, inv3)
    mat_add_scaled(L_star, Y1, inv3)
    mat_add_scaled(L_star, Z1, inv3)
    E_eff = [[0.5 * ((1.0 if i == j else 0.0) + L_star[i][j]) for j in range(2)] for i in range(2)]
    evL, ecL = jacobi_hermitian(L_star)
    psi_v = [ecL[r][-1] for r in range(2)]  # +1 eigenstate of L_{v_*}
    rho_v = [[psi_v[i] * psi_v[j].conjugate() for j in range(2)] for i in range(2)]
    tr_v = sum(E_eff[r][c] * rho_v[c][r] for r in range(2) for c in range(2)).real
    assert abs(tr_v - 1.0) < 1e-13
    max_eff_stab = max(dot(s, mat_vec(E_eff, s)).real for s in stabs1)
    cert_lb = tr_v - max_eff_stab  # certified exact convex-hull lower bound on D_tr(rho_v, STAB_1)
    assert abs(cert_lb - 0.5 * (1.0 - inv3)) < 1e-12 and cert_lb >= 1.0 / len(stabs1) - 1e-12
    assert (1.0 / 60.0) < (1.0 - 1.0 / sqrt(2.0)) / 6.0

    # 4a. Lemma A.2(b) single-exponential discrete-overlap bound 1/(32*d + 8*sqrt(d) + 1):
    #     (i) exhaustive pairwise nonzero overlap |<s1|s2>| >= 1/sqrt(d) on m=1 (15 pairs) & m=2 (1770 pairs),
    #         all 1080 Clifford-orbit overlaps |<000|s>| + 3000 random pairs on m=3 (asserting exact 1/sqrt(8));
    #     (ii) certified projective lower bounds on randomized noncommutative blocks (m=1,2,3) verifying
    #          isometry/partial-trace embedding, ||P_0 P_pm||=c, rho_+ V_+ - rho_- V_- = 2 c V_0 tau, and
    #          TRUE polytope distance lower bound >= 1/(32*d+8*sqrt(d)+1);
    #     (iii) explicit non-vacuous rank(T)=2 > rank(S)=1 (m=3, d=8) mechanism check verifying every step
    #           (nonempty G_0/B_0/G_pm/B_pm, good/bad split, Tr(S rho_0) >= 1-(16d+1)eps_0 > 0.5,
    #           ||S P_pm|| <= eta_pm, bad-component quadratic estimate, ||S rho_pm||_1, and matrix Holder chain);
    #     (iv) exact M_7 = 81,284,860,800, monotonicity and switching at K_3=3 across K_3=1..7.
    stabs2_a2 = pure_stab_states(2)
    stabs3_a2 = pure_stab_states(3)
    for m_ov, pool_ov in ((1, stabs1), (2, stabs2_a2)):
        d_ov = 1 << m_ov
        min_nz = 1.0
        nz_pairs = 0
        for i in range(len(pool_ov)):
            for j in range(i + 1, len(pool_ov)):
                ov = abs(dot(pool_ov[i], pool_ov[j]))
                if ov > 1e-12:
                    nz_pairs += 1
                    min_nz = min(min_nz, ov)
        assert nz_pairs > 0 and abs(min_nz - 1.0 / sqrt(d_ov)) < 1e-12
    # m=3: exhaustive over Clifford-orbit representative |000> (all 1080 states) + 3000 random pairs
    min_nz3_orb = 1.0
    nz3_orb = 0
    for s3 in stabs3_a2:
        ov0 = abs(s3[0])
        if ov0 > 1e-12:
            nz3_orb += 1
            min_nz3_orb = min(min_nz3_orb, ov0)
    assert nz3_orb > 100 and abs(min_nz3_orb - 1.0 / sqrt(8.0)) < 1e-12
    rng_a2 = Random(101)
    min_nz3 = 1.0
    nz3_hits = 0
    for _ in range(3000):
        s1, s2 = rng_a2.choice(stabs3_a2), rng_a2.choice(stabs3_a2)
        ov = abs(dot(s1, s2))
        if ov > 1e-12:
            nz3_hits += 1
            min_nz3 = min(min_nz3, ov)
    assert nz3_hits >= 500 and abs(min_nz3 - 1.0 / sqrt(8.0)) < 1e-12

    def _mat_dag(A):
        return [[A[i][j].conjugate() for i in range(len(A))] for j in range(len(A[0]))]

    def _op_norm(A):
        ev_n, _ = jacobi_hermitian(mat_mul(_mat_dag(A), A))
        return sqrt(max(0.0, max(ev_n)))

    def _trace_norm_rect(A):
        ev_r, _ = jacobi_hermitian(mat_mul(_mat_dag(A), A))
        return sum(sqrt(x) for x in ev_r if x > 1e-18)

    # (ii) Certified projective lower bounds on randomized noncommutative blocks (m=1,2,3)
    for m_b, pool_b in ((1, stabs1), (2, stabs2_a2), (3, stabs3_a2)):
        d_b = 1 << m_b
        c_b = 1.0 / (4.0 * sqrt(d_b))
        denom_b = 32.0 * d_b + 8.0 * sqrt(d_b) + 1.0
        for mult_b in ([1] if d_b < 4 else [1, 2]):
            cols_b = []
            for _ in range(2 * mult_b):
                v = [complex(rng_a2.gauss(0, 1), rng_a2.gauss(0, 1)) for _ in range(d_b)]
                for u in cols_b:
                    ov_u = dot(u, v)
                    v = [v[k] - ov_u * u[k] for k in range(d_b)]
                nrm_v = sqrt(dot(v, v).real)
                cols_b.append([z / nrm_v for z in v])
            V0 = [[cols_b[j][i] for j in range(mult_b)] for i in range(d_b)]
            V1 = [[cols_b[mult_b + j][i] for j in range(mult_b)] for i in range(d_b)]
            # Explicitly verify isometry conditions V0^dag V0 = V1^dag V1 = I and V0^dag V1 = 0
            for M_id in (mat_mul(_mat_dag(V0), V0), mat_mul(_mat_dag(V1), V1)):
                assert max(abs(M_id[i][j] - (1.0 if i == j else 0.0)) for i in range(mult_b) for j in range(mult_b)) < 1e-12
            V0dV1 = mat_mul(_mat_dag(V0), V1)
            assert max(abs(V0dV1[i][j]) for i in range(mult_b) for j in range(mult_b)) < 1e-12
            # Build purification |phi> in C^{mult_b} x C^{mult_b} and verify rho_v = Tr_{B^c}(|psi_v><psi_v|)
            if mult_b == 1:
                sch_w = [1.0]
            else:
                wt_b = rng_a2.uniform(0.15, 0.85)
                sch_w = [wt_b, 1.0 - wt_b]
            tau_b = [[(sch_w[i] if i == j else 0.0) + 0j for j in range(mult_b)] for i in range(mult_b)]
            sc_b = sqrt(1.0 - c_b * c_b)
            Vp = [[c_b * V0[i][j] + sc_b * V1[i][j] for j in range(mult_b)] for i in range(d_b)]
            Vm = [[-c_b * V0[i][j] + sc_b * V1[i][j] for j in range(mult_b)] for i in range(d_b)]
            P0 = mat_mul(V0, _mat_dag(V0))
            Pp = mat_mul(Vp, _mat_dag(Vp))
            Pm = mat_mul(Vm, _mat_dag(Vm))
            assert abs(_op_norm(mat_mul(P0, Pp)) - c_b) < 1e-12
            assert abs(_op_norm(mat_mul(P0, Pm)) - c_b) < 1e-12
            rho0 = mat_mul(mat_mul(V0, tau_b), _mat_dag(V0))
            rhop = mat_mul(mat_mul(Vp, tau_b), _mat_dag(Vp))
            rhom = mat_mul(mat_mul(Vm, tau_b), _mat_dag(Vm))
            # Check partial-trace realization: rho_v = sum_k sch_w[k] |V_v e_k><V_v e_k|
            for Vv, rhov in ((V0, rho0), (Vp, rhop), (Vm, rhom)):
                pt_check = [[sum(sch_w[k] * Vv[i][k] * Vv[j][k].conjugate() for k in range(mult_b)) for j in range(d_b)] for i in range(d_b)]
                assert max(abs(pt_check[i][j] - rhov[i][j]) for i in range(d_b) for j in range(d_b)) < 1e-13
            rpVp, rmVm, V0t = mat_mul(rhop, Vp), mat_mul(rhom, Vm), mat_mul(V0, tau_b)
            assert max(abs((rpVp[i][j] - rmVm[i][j]) - 2.0 * c_b * V0t[i][j]) for i in range(d_b) for j in range(mult_b)) < 1e-12
            # Certified projective lower bound 1 - max_{s in STAB} <s|P_v|s> <= D_tr(rho_v, STAB)
            cert_lbs = [1.0 - max(dot(s, mat_vec(Pv, s)).real for s in pool_b) for Pv in (P0, Pp, Pm)]
            assert max(cert_lbs) >= 1.0 / denom_b - 1e-12

    # (iii) Explicit NON-VACUOUS Lemma A.2(b) mechanism check on m=3 (d=8, mult=2) with rank(T)=2 > rank(S)=1 > 0!
    d3_a2 = 8
    c3 = 1.0 / (4.0 * sqrt(d3_a2))          # ~0.08839
    eta0_3 = c3
    etapm_3 = 1.0 / (2.0 * sqrt(d3_a2))     # ~0.17678
    # Choose V0 = [|000>, cos(beta)|001> + sin(beta)|010>] with sin(beta)=0.11 > eta0_3,
    # while |00+> = (|000>+|001>)/sqrt(2) has ||(I-P0)|00+>|| = 0.11/sqrt(2) ~ 0.07778 < eta0_3!
    # Thus BOTH |000> and |00+> lie in G_0 (rank(T)=2), yet T(I-P0)T has eigenvalues 0 and 0.11^2 > eta0_3^2 -> rank(S)=1!
    sb3 = 0.11
    cb3 = sqrt(1.0 - sb3 * sb3)
    V0_nv = [[0j, 0j] for _ in range(d3_a2)]
    V0_nv[0][0] = 1.0 + 0j
    V0_nv[1][1] = cb3 + 0j
    V0_nv[2][1] = sb3 + 0j
    V1_nv = [[0j, 0j] for _ in range(d3_a2)]
    V1_nv[4][0] = 1.0 + 0j                   # |100> (orthogonal to V0_nv)
    V1_nv[5][1] = 1.0 + 0j                   # |101> (orthogonal to V0_nv)
    sc3 = sqrt(1.0 - c3 * c3)
    Vp_nv = [[c3 * V0_nv[i][j] + sc3 * V1_nv[i][j] for j in range(2)] for i in range(d3_a2)]
    Vm_nv = [[-c3 * V0_nv[i][j] + sc3 * V1_nv[i][j] for j in range(2)] for i in range(d3_a2)]
    tau_nv = [[0.998 + 0j, 0j], [0j, 0.002 + 0j]]
    P0_nv = mat_mul(V0_nv, _mat_dag(V0_nv))
    Pp_nv = mat_mul(Vp_nv, _mat_dag(Vp_nv))
    Pm_nv = mat_mul(Vm_nv, _mat_dag(Vm_nv))
    rho0_nv = mat_mul(mat_mul(V0_nv, tau_nv), _mat_dag(V0_nv))
    rhop_nv = mat_mul(mat_mul(Vp_nv, tau_nv), _mat_dag(Vp_nv))
    rhom_nv = mat_mul(mat_mul(Vm_nv, tau_nv), _mat_dag(Vm_nv))
    s_000 = [1.0 + 0j if x == 0 else 0j for x in range(d3_a2)]
    s_00p = [1.0 / sqrt(2.0) + 0j if x in (0, 1) else 0j for x in range(d3_a2)]
    s_100 = [1.0 + 0j if x == 4 else 0j for x in range(d3_a2)]
    s_111 = [1.0 + 0j if x == 7 else 0j for x in range(d3_a2)]
    ens0_nv = [(0.996, s_000), (0.003, s_00p), (0.001, s_111)]
    ensp_nv = [(0.95, s_100), (0.05, s_000)]
    ensm_nv = [(0.95, s_100), (0.05, s_000)]

    def _dm_from_ens(ens):
        return [[sum(p * st[i] * st[j].conjugate() for p, st in ens) for j in range(d3_a2)] for i in range(d3_a2)]

    def _pnorm3(P_op, st):
        Pv = mat_vec(P_op, st)
        return sqrt(sum(abs(st[k] - Pv[k]) ** 2 for k in range(d3_a2)))

    sig0_nv, sigp_nv, sigm_nv = _dm_from_ens(ens0_nv), _dm_from_ens(ensp_nv), _dm_from_ens(ensm_nv)
    e0_nv = trace_dist_herm(rho0_nv, sig0_nv)
    ep_nv = trace_dist_herm(rhop_nv, sigp_nv)
    em_nv = trace_dist_herm(rhom_nv, sigm_nv)
    G0_nv = [(p, st) for p, st in ens0_nv if _pnorm3(P0_nv, st) < eta0_3]
    B0_nv = [(p, st) for p, st in ens0_nv if _pnorm3(P0_nv, st) >= eta0_3]
    Gp_nv = [(p, st) for p, st in ensp_nv if _pnorm3(Pp_nv, st) < etapm_3]
    Bp_nv = [(p, st) for p, st in ensp_nv if _pnorm3(Pp_nv, st) >= etapm_3]
    assert len(G0_nv) == 2 and len(B0_nv) == 1 and len(Gp_nv) == 1 and len(Bp_nv) == 1
    for _, s0_v in G0_nv:
        for _, sp_v in Gp_nv:
            assert abs(dot(s0_v, sp_v)) < 1e-13
    # Build T onto span(G0_nv) (rank 2) and S = T 1_{[0, eta0^2]}(T(I-P0)T) (strictly rank 1!)
    basis_Tnv = []
    for _, s0_v in G0_nv:
        v = list(s0_v)
        for u in basis_Tnv:
            ov_u = dot(u, v)
            v = [v[k] - ov_u * u[k] for k in range(d3_a2)]
        nrm_v = sqrt(dot(v, v).real)
        if nrm_v > 1e-12:
            basis_Tnv.append([z / nrm_v for z in v])
    assert len(basis_Tnv) == 2
    I_m_P0_nv = [[(1.0 if i == j else 0.0) - P0_nv[i][j] for j in range(d3_a2)] for i in range(d3_a2)]
    U_Tnv = [[basis_Tnv[j][i] for j in range(2)] for i in range(d3_a2)]
    ev_Tnv, ec_Tnv = jacobi_hermitian(mat_mul(mat_mul(_mat_dag(U_Tnv), I_m_P0_nv), U_Tnv))
    S_nv = [[0j] * d3_a2 for _ in range(d3_a2)]
    rk_Snv = 0
    for k_ev, val_ev in enumerate(ev_Tnv):
        if val_ev <= eta0_3 * eta0_3 + 1e-13:
            rk_Snv += 1
            vf = [sum(U_Tnv[i][r] * ec_Tnv[r][k_ev] for r in range(2)) for i in range(d3_a2)]
            for i in range(d3_a2):
                for j in range(d3_a2):
                    S_nv[i][j] += vf[i] * vf[j].conjugate()
    assert rk_Snv == 1  # genuine strict spectral truncation rank(T)=2 > rank(S)=1!
    I_m_Snv = [[(1.0 if i == j else 0.0) - S_nv[i][j] for j in range(d3_a2)] for i in range(d3_a2)]
    sig0_good, sig0_bad = _dm_from_ens(G0_nv), _dm_from_ens(B0_nv)
    tr_ImS_good = sum(I_m_Snv[i][j] * sig0_good[j][i] for i in range(d3_a2) for j in range(d3_a2)).real
    tr_ImP_good = sum(I_m_P0_nv[i][j] * sig0_good[j][i] for i in range(d3_a2) for j in range(d3_a2)).real
    tr_ImS_bad = sum(I_m_Snv[i][j] * sig0_bad[j][i] for i in range(d3_a2) for j in range(d3_a2)).real
    tr_ImP_bad = sum(I_m_P0_nv[i][j] * sig0_bad[j][i] for i in range(d3_a2) for j in range(d3_a2)).real
    assert tr_ImS_good <= (tr_ImP_good / (eta0_3 ** 2)) + 1e-12
    assert tr_ImS_bad <= (tr_ImP_bad / (eta0_3 ** 2)) + 1e-12
    tr_S_rho0_nv = sum(S_nv[i][j] * rho0_nv[j][i] for i in range(d3_a2) for j in range(d3_a2)).real
    rhs_S0 = 1.0 - (16.0 * d3_a2 + 1.0) * e0_nv
    assert rhs_S0 > 0.5 and tr_S_rho0_nv >= rhs_S0 - 1e-11  # strictly NON-VACUOUS!
    assert _op_norm(mat_mul(S_nv, I_m_P0_nv)) <= eta0_3 + 1e-12
    for Pp_i, rhop_i, sigp_i, ep_i in ((Pp_nv, rhop_nv, sigp_nv, ep_nv), (Pm_nv, rhom_nv, sigm_nv, em_nv)):
        assert _op_norm(mat_mul(S_nv, Pp_i)) <= etapm_3 + 1e-12
        for _, st_bad in Bp_nv:
            ns_bad = sqrt(dot(mat_vec(S_nv, st_bad), mat_vec(S_nv, st_bad)).real)
            p_bad = _pnorm3(Pp_i, st_bad)
            assert ns_bad <= 4.0 * sqrt(d3_a2) * (p_bad ** 2) + 1e-12
        assert _trace_norm_rect(mat_mul(S_nv, sigp_i)) <= 4.0 * sqrt(d3_a2) * ep_i + 1e-11
        assert _trace_norm_rect(mat_mul(S_nv, rhop_i)) <= (2.0 + 4.0 * sqrt(d3_a2)) * ep_i + 1e-11
    # Verify final matrix Holder chain 2c Tr(S rho0) <= 2c ||S V0 tau||_1 = ||S rho+ V+ - S rho- V-||_1 <= ||S rho+||_1 + ||S rho-||_1
    SV0t_n1 = _trace_norm_rect(mat_mul(S_nv, mat_mul(V0_nv, tau_nv)))
    SrpVp = mat_mul(mat_mul(S_nv, rhop_nv), Vp_nv)
    SrmVm = mat_mul(mat_mul(S_nv, rhom_nv), Vm_nv)
    diff_S = [[SrpVp[i][j] - SrmVm[i][j] for j in range(2)] for i in range(d3_a2)]
    diff_Sn1 = _trace_norm_rect(diff_S)
    n1_p = _trace_norm_rect(mat_mul(S_nv, rhop_nv))
    n1_m = _trace_norm_rect(mat_mul(S_nv, rhom_nv))
    assert 2.0 * c3 * tr_S_rho0_nv <= 2.0 * c3 * SV0t_n1 + 1e-12
    assert abs(2.0 * c3 * SV0t_n1 - diff_Sn1) < 1e-12
    assert diff_Sn1 <= n1_p + n1_m + 1e-11

    # (iv) Exact M_7 = 81,284,860,800, monotonicity & branch switch across K_3 = 1..7
    prev_e0 = 1.0
    for K_i in range(1, 8):
        M_i = 1 << K_i
        for j_m in range(1, K_i + 1):
            M_i *= (1 << j_m) + 1
        d_i = 1 << K_i
        b_cap = 1.0 / M_i
        b_se = 1.0 / (32.0 * d_i + 8.0 * sqrt(d_i) + 1.0)
        e0_i = max(b_cap, b_se)
        assert e0_i < prev_e0
        prev_e0 = e0_i
        if K_i <= 2:
            assert b_cap > b_se
        else:
            assert b_se > b_cap
        if K_i >= 2:
            assert e0_i < (1.0 - 1.0 / sqrt(2.0)) / 6.0
        if K_i == 7:
            M7, eps0_7 = M_i, e0_i
    assert M7 == 81284860800
    ratio_k7 = eps0_7 * M7
    assert abs(eps0_7 - 1.0 / (32.0 * 128.0 + 8.0 * sqrt(128.0) + 1.0)) < 1e-15 and ratio_k7 > 1.94e7

    # 4b. Explicit mu_P = 0 boundary test: eigensolver-computed E_0(A_P) gives E_0(A_P) P E_0(A_P) != 0
    #     while nonzero joint spectral projector T = Q_P E_0(A_P) (Tr(T) = 1) gives T P T = 0.
    v_p0 = [1.0 / sqrt(2.0), 1.0 / sqrt(2.0), 0.0, 0.0]
    v_01 = [0.0, 0.0, 1.0, 0.0]
    Q_zero = [[v_p0[i] * v_p0[j] + v_01[i] * v_01[j] for j in range(4)] for i in range(4)]
    P_zero = pauli_matrix_real(0, 1, 2)  # Z_0
    A_zero = mat_mul(mat_mul(Q_zero, P_zero), Q_zero)
    ev_z, ec_z = jacobi_symmetric(A_zero)
    E0_zero = [[0.0] * 4 for _ in range(4)]
    zero_mult = 0
    for k_ev, val_ev in enumerate(ev_z):
        if abs(val_ev) < 1e-12:
            zero_mult += 1
            for i in range(4):
                for j in range(4):
                    E0_zero[i][j] += ec_z[i][k_ev] * ec_z[j][k_ev]
    assert zero_mult == 3
    AE0 = mat_mul(A_zero, E0_zero)
    assert max(abs(AE0[i][j]) for i in range(4) for j in range(4)) < 1e-13
    E0PE0 = mat_mul(mat_mul(E0_zero, P_zero), E0_zero)
    assert max(abs(E0PE0[i][j]) for i in range(4) for j in range(4)) > 0.99  # |11> lies in ker(Q_P) with <Z_0> = -1
    T_zero = mat_mul(Q_zero, E0_zero)
    assert abs(sum(T_zero[i][i] for i in range(4)) - 1.0) < 1e-13  # T_zero is nonzero rank-1 projector |+0><+0|
    TPT_zero = mat_mul(mat_mul(T_zero, P_zero), T_zero)
    assert max(abs(TPT_zero[i][j]) for i in range(4) for j in range(4)) < 1e-13

    # 5. Non-vacuous Proposition 1 LINEAR 6*eps_ref stability check + 300 randomized 1-3q checks
    #    (rank-1 and rank-2 orthogonal projectors T satisfying T P T = mu T) verifying Eq. (A4)-(A5).
    th_q = 0.008
    u0 = [cos(th_q), sin(th_q), 0.0, 0.0]
    u1 = [0.0, 0.0, cos(th_q), -sin(th_q)]
    Q_mat = [[u0[i] * u0[j] + u1[i] * u1[j] for j in range(4)] for i in range(4)]
    P_mat = pauli_matrix_real(0, 1, 2)  # Z_0
    A_P = mat_mul(mat_mul(Q_mat, P_mat), Q_mat)
    evA, ecA = jacobi_symmetric(A_P)
    mu_P = evA[-1]
    assert abs(mu_P - cos(2.0 * th_q)) < 1e-12
    T_mat = Q_mat
    TPT = mat_mul(mat_mul(T_mat, P_mat), T_mat)
    assert all(abs(TPT[i][j] - mu_P * T_mat[i][j]) < 1e-12 for i in range(4) for j in range(4))
    psi_A = [ecA[r][-1] for r in range(4)]
    rho_psiA = [[psi_A[i] * psi_A[j] for j in range(4)] for i in range(4)]
    stabs2 = pure_stab_states(2)
    best_s = min(
        stabs2,
        key=lambda s: trace_dist_herm(rho_psiA, [[s[i] * s[j].conjugate() for j in range(4)] for i in range(4)]),
    )
    sigma_ref = [[best_s[i] * best_s[j].conjugate() for j in range(4)] for i in range(4)]
    eps_ref = trace_dist_herm(rho_psiA, sigma_ref)
    r_s = dot(best_s, mat_vec(T_mat, best_s)).real
    x_s = dot(best_s, mat_vec(P_mat, best_s)).real
    assert 1.0 - r_s <= eps_ref + 1e-12
    if x_s > 0.5:
        assert r_s <= 0.5 * (1.0 + mu_P) + 1e-12
    assert mu_P * (1.0 - mu_P) <= 2.0 * (2.0 - mu_P) * eps_ref + 1e-12
    prop1_lin = 6.0 * eps_ref
    assert prop1_lin < 0.06  # strictly non-vacuous (< 0.5)
    assert min(abs(mu_P), abs(mu_P - 1.0), abs(mu_P + 1.0)) <= prop1_lin + 1e-12

    # 300 randomized 1-3 qubit projector T checks against genuine distinct-state mixed stabilizer states
    # (100 rank-1 for m=1; 50 rank-1 + 50 rank-2 for m=2,3), including >= 60 strictly non-vacuous 6*eps < 0.25 checks
    stabs3 = pure_stab_states(3)
    rng_p1 = Random(2027)
    stab_pools = {1: stabs1, 2: stabs2, 3: stabs3}
    rank2_count = 0
    nonvac_p1 = 0
    for m_q in (1, 2, 3):
        dim_m = 1 << m_q
        Pm_diag = [1.0 if (idx & 1) == 0 else -1.0 for idx in range(dim_m)]  # Z_0
        pool = stab_pools[m_q]
        for trial in range(100):
            use_rank2 = (m_q >= 2 and trial >= 50)
            make_close = (trial % 4 == 0)  # 25% near-stabilizer perturbations ensuring non-vacuous 6*eps < 0.25!
            if not use_rank2:
                if make_close:
                    base_st = pool[rng_p1.randrange(len(pool))]
                    rv = [complex(rng_p1.gauss(0, 1), rng_p1.gauss(0, 1)) for _ in range(dim_m)]
                    ov = dot(base_st, rv)
                    perp = [rv[k] - ov * base_st[k] for k in range(dim_m)]
                    np_v = sqrt(dot(perp, perp).real)
                    th_c = rng_p1.uniform(0.005, 0.025)
                    v1 = [cos(th_c) * base_st[k] + sin(th_c) * (perp[k] / np_v) for k in range(dim_m)]
                    others = [s for s in pool if s is not base_st]
                    chosen = [base_st] + rng_p1.sample(others, 2)
                    ps_m = [0.985, 0.01, 0.005]
                else:
                    v1 = [complex(rng_p1.gauss(0, 1), rng_p1.gauss(0, 1)) for _ in range(dim_m)]
                    n1 = sqrt(dot(v1, v1).real)
                    v1 = [z / n1 for z in v1]
                    chosen = rng_p1.sample(pool, 3)  # 3 strictly distinct pure stabilizer states
                    ws_raw = [rng_p1.random() + 0.05 for _ in range(3)]
                    w_sum = sum(ws_raw)
                    ps_m = [w / w_sum for w in ws_raw]
                mu_r = sum(Pm_diag[i] * (abs(v1[i]) ** 2) for i in range(dim_m))
                T_vecs = [v1]
            else:
                # Build genuine random rank-2 orthogonal projector T satisfying T Z_0 T = mu_r T exactly
                rank2_count += 1
                half = dim_m // 2
                def rand_on_pair(hdim):
                    a = [complex(rng_p1.gauss(0, 1), rng_p1.gauss(0, 1)) for _ in range(hdim)]
                    na = sqrt(dot(a, a).real)
                    a = [z / na for z in a]
                    b = [complex(rng_p1.gauss(0, 1), rng_p1.gauss(0, 1)) for _ in range(hdim)]
                    ov = dot(a, b)
                    b = [b[k] - ov * a[k] for k in range(hdim)]
                    nb = sqrt(dot(b, b).real)
                    b = [z / nb for z in b]
                    return a, b
                if make_close:
                    # Near two computational-basis stabilizer states |0,0,...> and |0,1,...> with small rotation th_r
                    th_r = rng_p1.uniform(0.005, 0.02)
                    mu_r = cos(2.0 * th_r)
                    u1_h = [1.0 + 0j if k == 0 else 0j for k in range(half)]
                    u2_h = [1.0 + 0j if k == 1 else 0j for k in range(half)]
                    w1_h, w2_h = rand_on_pair(half)
                    s_a = [1.0 + 0j if idx == 0 else 0j for idx in range(dim_m)]
                    s_b = [1.0 + 0j if idx == 2 else 0j for idx in range(dim_m)]
                    s_c = [1.0 + 0j if idx == 1 else 0j for idx in range(dim_m)]
                    chosen = [s_a, s_b, s_c]
                    ps_m = [0.495, 0.495, 0.01]
                else:
                    th_r = rng_p1.uniform(0.0, pi / 2.0)
                    mu_r = cos(2.0 * th_r)
                    u1_h, u2_h = rand_on_pair(half)
                    w1_h, w2_h = rand_on_pair(half)
                    chosen = rng_p1.sample(pool, 3)  # 3 strictly distinct pure stabilizer states
                    ws_raw = [rng_p1.random() + 0.05 for _ in range(3)]
                    w_sum = sum(ws_raw)
                    ps_m = [w / w_sum for w in ws_raw]
                v1 = [0j] * dim_m
                v2 = [0j] * dim_m
                cth, sth = cos(th_r), sin(th_r)
                for k in range(half):
                    v1[2 * k] = cth * u1_h[k]
                    v1[2 * k + 1] = sth * w1_h[k]
                    v2[2 * k] = cth * u2_h[k]
                    v2[2 * k + 1] = sth * w2_h[k]
                T_vecs = [v1, v2]
                # Verify T P T = mu_r T on the spanning basis {v1, v2}
                assert abs(dot(v1, v2)) < 1e-12
                assert abs(sum(Pm_diag[i] * v1[i].conjugate() * v2[i] for i in range(dim_m))) < 1e-12
                assert abs(sum(Pm_diag[i] * (abs(v1[i]) ** 2) for i in range(dim_m)) - mu_r) < 1e-12
                assert abs(sum(Pm_diag[i] * (abs(v2[i]) ** 2) for i in range(dim_m)) - mu_r) < 1e-12
            # Build exact density matrix rho_T = T / rank(T) and genuine mixed stabilizer state sigma
            rk = len(T_vecs)
            rho_T = [[sum(tv[i] * tv[j].conjugate() for tv in T_vecs) / rk for j in range(dim_m)] for i in range(dim_m)]
            sig_m = [[0j] * dim_m for _ in range(dim_m)]
            for p_w, st in zip(ps_m, chosen):
                for i in range(dim_m):
                    for j in range(dim_m):
                        sig_m[i][j] += p_w * st[i] * st[j].conjugate()
            eps_ex = trace_dist_herm(rho_T, sig_m)
            sgn_mu = 1.0 if mu_r >= 0.0 else -1.0
            abs_mu = abs(mu_r)
            tr_IT_sig = 0.0
            a_wt = 0.0
            for p_w, st in zip(ps_m, chosen):
                xs_v = sgn_mu * sum(Pm_diag[i] * (abs(st[i]) ** 2) for i in range(dim_m))
                rs_v = sum(abs(dot(tv, st)) ** 2 for tv in T_vecs)
                if xs_v > 0.5:
                    assert rs_v <= 0.5 * (1.0 + abs_mu) + 1e-12
                    a_wt += p_w
                tr_IT_sig += p_w * max(0.0, 1.0 - rs_v)
            assert tr_IT_sig <= eps_ex + 1e-11
            assert 0.5 * (1.0 - abs_mu) * a_wt <= tr_IT_sig + 1e-12
            assert abs_mu * (1.0 - abs_mu) <= 2.0 * (2.0 - abs_mu) * eps_ex + 1e-11
            assert min(abs_mu, 1.0 - abs_mu) <= 6.0 * eps_ex + 1e-11
            if 6.0 * eps_ex < 0.25:
                nonvac_p1 += 1
    assert rank2_count == 100 and nonvac_p1 >= 60

    # 6. Commuting 3-qubit CCZ triangle witness (cross-checking analytic App. D.3 over all 1080 STAB_3^pure)
    psi_ccz = [((-1.0 if x == 7 else 1.0) / sqrt(8.0)) + 0j for x in range(8)]

    def make_K(target):
        M = [[0j] * 8 for _ in range(8)]
        others = [q for q in range(3) if q != target]
        for col in range(8):
            sgn = -1.0 if (((col >> others[0]) & 1) and ((col >> others[1]) & 1)) else 1.0
            M[col ^ (1 << target)][col] = sgn
        return M

    Ks = [make_K(q) for q in range(3)]
    for i in range(3):
        for j in range(3):
            AB, BA = mat_mul(Ks[i], Ks[j]), mat_mul(Ks[j], Ks[i])
            assert all(abs(AB[r][c] - BA[r][c]) < 1e-12 for r in range(8) for c in range(8))
        Kpsi = mat_vec(Ks[i], psi_ccz)
        assert all(abs(Kpsi[r] - psi_ccz[r]) < 1e-12 for r in range(8))
        assert abs(max(dot(s, mat_vec(Ks[i], s)).real for s in stabs3) - 1.0) < 1e-12

    H_ccz = [[1.5 if i == j else 0j for j in range(8)] for i in range(8)]
    for K in Ks:
        mat_add_scaled(H_ccz, K, -0.5)
    ev_ccz, _ = jacobi_hermitian(H_ccz)
    assert abs(ev_ccz[0]) < 1e-12 and abs(ev_ccz[1] - 1.0) < 1e-12
    E_stab_ccz = min(dot(s, mat_vec(H_ccz, s)).real for s in stabs3)
    max_fid_ccz = max(abs(dot(s, psi_ccz)) ** 2 for s in stabs3)
    assert abs(E_stab_ccz - 0.5) < 1e-12 and abs(max_fid_ccz - 9.0 / 16.0) < 1e-12
    rho01 = reduced_dm(psi_ccz, 3, [0, 1])
    s_pp, s_cz = [0.5, 0.5, 0.5, 0.5], [0.5, 0.5, 0.5, -0.5]
    mix01 = [[0.5 * (s_pp[i] * s_pp[j] + s_cz[i] * s_cz[j]) for j in range(4)] for i in range(4)]
    assert max(abs(rho01[i][j] - mix01[i][j]) for i in range(4) for j in range(4)) < 1e-14
    return (
        f"K2=5, 12q 3-dim direct-sum (4096-basis dim=3 + 2-sector), LemA2 S^2+single-exp (K3=7: {eps0_7:.3e}, {ratio_k7:.2e}x, rkT=2>rkS=1), "
        f"mu_P=0, Prop1 6*eps_ref={prop1_lin:.4f}<0.06 (+300 rand rk1/rk2), CCZ E_stab={E_stab_ccz:.2f}"
    )


def hjw_and_twirl():
    """Group 2: Verify non-degenerate m-centered HJW remote steering (<F>=0.2, shifted m),
    closed-form thin-QR + 2x2 polar-factor Uhlmann-aligned Theorem 2 indicator steering F=2N_+-I &
    3-outcome joint Hellinger linear Eq. (B2) with constant (4+6*sqrt(2)) across 400 purifications
    (seeds 2028 & 297, stress cases incl. seed 39 & tiny-det, m=1, e_loc>1/2, label-swap Eq. (B2)
    control), Parseval l1, and 64 Pauli multipliers of a 3-qubit L^perp twirl."""
    ensemble = [
        (0.50, (1.0 + 0j, 0j)),
        (0.35, (1.0 / sqrt(2.0), 1j / sqrt(2.0))),
        (0.15, (1.0 / sqrt(2.0), -1j / sqrt(2.0))),
    ]
    rho = [[sum(p * s[i] * s[j].conjugate() for p, s in ensemble) for j in range(2)] for i in range(2)]
    lam, eigU = jacobi_hermitian(rho)
    vs = [
        [sqrt(p / lam[l_idx]) * dot([eigU[r][l_idx] for r in range(2)], s).conjugate() for l_idx in range(2)]
        for p, s in ensemble
    ]
    for i, j in product(range(2), repeat=2):
        assert abs(sum(v[i] * v[j].conjugate() for v in vs) - (i == j)) < 1e-13

    psi_tilde = [0j] * 4
    for l_idx in range(2):
        for a in range(2):
            psi_tilde[a + 2 * l_idx] = sqrt(lam[l_idx]) * eigU[a][l_idx]
    Z_A = pauli_matrix_complex("ZI")
    for m_test in (0.5, 0.2, -0.3):
        F_E = [[0j, 0j], [0j, 0j]]
        expected_rhs = 0.0
        for (p, s), v in zip(ensemble, vs):
            x_s = abs(s[0]) ** 2 - abs(s[1]) ** 2
            diff = x_s - m_test
            sgn = 1.0 if diff > 0 else (-1.0 if diff < 0 else 0.0)
            expected_rhs += p * abs(diff)
            for i, j in product(range(2), repeat=2):
                F_E[i][j] += sgn * v[i] * v[j].conjugate()
        F_full = [[F_E[e1][e2] if a1 == a2 else 0j for e2 in range(2) for a2 in range(2)] for e1 in range(2) for a1 in range(2)]
        Fpsi = mat_vec(F_full, psi_tilde)
        joint = dot(psi_tilde, mat_vec(Z_A, Fpsi)).real
        mean_F = dot(psi_tilde, Fpsi).real
        if m_test == -0.3:
            assert abs(mean_F - 1.0) < 1e-13
        dist_m = min(abs(m_test), abs(m_test - 1.0), abs(m_test + 1.0))
        assert abs((joint - m_test * mean_F) - expected_rhs) < 1e-13
        assert expected_rhs >= dist_m - 1e-13

    # Asymmetric weights where <F> = 0.2 != 0 and F != +-I
    ens2 = [(0.60, (1.0 + 0j, 0j)), (0.25, (1.0 / sqrt(2.0), 1j / sqrt(2.0))), (0.15, (1.0 / sqrt(2.0), -1j / sqrt(2.0)))]
    rho2 = [[sum(p * s[i] * s[j].conjugate() for p, s in ens2) for j in range(2)] for i in range(2)]
    lam2, eigU2 = jacobi_hermitian(rho2)
    vs2 = [[sqrt(p / lam2[l]) * dot([eigU2[r][l] for r in range(2)], s).conjugate() for l in range(2)] for p, s in ens2]
    pt2 = [0j] * 4
    for l in range(2):
        for a in range(2):
            pt2[a + 2 * l] = sqrt(lam2[l]) * eigU2[a][l]
    m2 = 0.25
    FE2 = [[0j, 0j], [0j, 0j]]
    rhs2 = 0.0
    for (p, s), v in zip(ens2, vs2):
        xs = abs(s[0]) ** 2 - abs(s[1]) ** 2
        sgn = 1.0 if xs > m2 else (-1.0 if xs < m2 else 0.0)
        rhs2 += p * abs(xs - m2)
        for i, j in product(range(2), repeat=2):
            FE2[i][j] += sgn * v[i] * v[j].conjugate()
    F2 = [[FE2[e1][e2] if a1 == a2 else 0j for e2 in range(2) for a2 in range(2)] for e1 in range(2) for a1 in range(2)]
    F2pt = mat_vec(F2, pt2)
    j2 = dot(pt2, mat_vec(Z_A, F2pt)).real
    mf2 = dot(pt2, F2pt).real
    assert abs(mf2 - 0.2) < 1e-12
    assert abs((j2 - m2 * mf2) - rhs2) < 1e-13 and rhs2 >= 0.25 - 1e-13

    # Verify Uhlmann-aligned Theorem 2 indicator steering F = 2 N_+ - I and tightened 3-outcome joint
    # Hellinger linear Eq. (B2) with constant (4 + 6*sqrt(2)) across 400 3-qubit purifications
    # (two independent seeds 2028 & 297, incl. empty-N_+, m=1, e_loc>1/2 with nonempty N_+, stress cases
    # incl. rank-1/rank-2/seed-39/tiny-det) PLUS environment label-swap (0 <-> 1) Eq. (B2) control!
    def uhlmann_align_E(psi_target, psi_std, dA, dE):
        """Exact closed-form Uhlmann alignment on E for dA=2 via thin QR + exact 2x2 polar factor
        (zero normal-equation squaring, zero rank-threshold artifacts, machine-precision for all ranks)."""
        assert dA == 2

        def _qr_complete(cols_in):
            # Given 2 vectors in C^{dE} (columns of Psi^dag or Psi_std^dag), build dE x dE unitary Q
            # and 2 x 2 upper-triangular R with [col0, col1] = Q[:, :2] @ R.
            q_cols = []
            R = [[0j, 0j], [0j, 0j]]
            for j in range(2):
                v = list(cols_in[j])
                for _ in range(2):
                    for i in range(j):
                        rij = dot(q_cols[i], v)
                        R[i][j] += rij
                        v = [v[r] - rij * q_cols[i][r] for r in range(dE)]
                nrm = sqrt(dot(v, v).real)
                if nrm > 1e-15:
                    R[j][j] = nrm + 0j
                    q_cols.append([x / nrm for x in v])
                else:
                    R[j][j] = 0j
                    # Pick any unit vector orthogonal to existing q_cols
                    for e_idx in range(dE):
                        u = [1.0 + 0j if r == e_idx else 0j for r in range(dE)]
                        for _ in range(2):
                            for prev in q_cols:
                                ov_p = dot(prev, u)
                                u = [u[r] - ov_p * prev[r] for r in range(dE)]
                        nu = sqrt(dot(u, u).real)
                        if nu > 1e-6:
                            q_cols.append([x / nu for x in u])
                            break
            while len(q_cols) < dE:
                for e_idx in range(dE):
                    u = [1.0 + 0j if r == e_idx else 0j for r in range(dE)]
                    for _ in range(2):
                        for prev in q_cols:
                            ov_p = dot(prev, u)
                            u = [u[r] - ov_p * prev[r] for r in range(dE)]
                    nu = sqrt(dot(u, u).real)
                    if nu > 1e-6:
                        q_cols.append([x / nu for x in u])
                        break
            Q = [[q_cols[c][r] for c in range(dE)] for r in range(dE)]
            return Q, R

        # Psi^dag has columns c_a[ep] = conj(psi_target[a + 2*ep]); Psi_std^dag has columns d_a[e] = conj(psi_std[a + 2*e])
        cols1 = [[psi_target[a + 2 * ep].conjugate() for ep in range(dE)] for a in range(2)]
        cols2 = [[psi_std[a + 2 * e].conjugate() for e in range(dE)] for a in range(2)]
        Q1, R1 = _qr_complete(cols1)
        Q2, R2 = _qr_complete(cols2)
        # K = Psi^dag Psi_std = Q1[:, :2] @ (R1 @ R2^dag) @ Q2[:, :2]^dag
        R2dag = [[R2[j][i].conjugate() for j in range(2)] for i in range(2)]
        M = mat_mul(R1, R2dag)
        a_m, b_m, c_m, d_m = M[0][0], M[0][1], M[1][0], M[1][1]
        det_m = a_m * d_m - b_m * c_m
        abs_det = abs(det_m)
        ph = (det_m / abs_det) if abs_det > 0.0 else (1.0 + 0j)
        Z = [
            [a_m + ph * d_m.conjugate(), b_m - ph * c_m.conjugate()],
            [c_m - ph * b_m.conjugate(), d_m + ph * a_m.conjugate()],
        ]
        s_norm = sqrt(abs(a_m) ** 2 + abs(b_m) ** 2 + abs(c_m) ** 2 + abs(d_m) ** 2 + 2.0 * abs_det)
        if s_norm > 0.0:
            Upol = [[Z[i][j] / s_norm for j in range(2)] for i in range(2)]
        else:
            Upol = [[1.0 + 0j, 0j], [0j, 1.0 + 0j]]
        # Block diagonal B = diag(Upol^dag, I_{dE-2}), W_E^T = Q2 @ B @ Q1^dag => W_E = (Q2 @ B @ Q1^dag)^T
        B_blk = [[0j] * dE for _ in range(dE)]
        for i in range(2):
            for j in range(2):
                B_blk[i][j] = Upol[j][i].conjugate()
        for i in range(2, dE):
            B_blk[i][i] = 1.0 + 0j
        Q1dag = [[Q1[j][i].conjugate() for j in range(dE)] for i in range(dE)]
        W_ET = mat_mul(mat_mul(Q2, B_blk), Q1dag)
        W_E = [[W_ET[j][i] for j in range(dE)] for i in range(dE)]
        WdagW = mat_mul([[W_E[j][i].conjugate() for j in range(dE)] for i in range(dE)], W_E)
        assert max(abs(WdagW[i][j] - (1.0 if i == j else 0.0)) for i in range(dE) for j in range(dE)) < 1e-12
        psi_opt = [0j] * (dA * dE)
        for a in range(dA):
            for ep in range(dE):
                psi_opt[a + dA * ep] = sum(W_E[ep][e] * psi_std[a + dA * e] for e in range(dE))
        return W_E, psi_opt

    def det_2x2_cauchy_binet(psi_vec, dE):
        # Cancellation-free Cauchy-Binet formula det(rho_A) = sum_{e1 < e2} |psi(0,e1)*psi(1,e2) - psi(0,e2)*psi(1,e1)|^2
        total = 0.0
        for e1 in range(dE):
            a0, a1 = psi_vec[2 * e1], psi_vec[2 * e1 + 1]
            for e2 in range(e1 + 1, dE):
                b0, b1 = psi_vec[2 * e2], psi_vec[2 * e2 + 1]
                total += abs(a0 * b1 - b0 * a1) ** 2
        return total

    c_lin = 4.0 + 6.0 * sqrt(2.0)
    a_opt = 1.0 / sqrt(2.0)
    stabA_1q = [
        (1, (1.0 + 0j, 0j)),                                    # |0>, x=+1
        (-1, (0j, 1.0 + 0j)),                                   # |1>, x=-1
        (0, (1.0 / sqrt(2.0) + 0j, 1.0 / sqrt(2.0) + 0j)),      # |+>, x=0
    ]
    # 3-qubit space: qubit 0 = A, qubits {1,2} = E (dim 4; flags k=0,1,2 correspond to x=+1,-1,0)
    Z0_3q = pauli_matrix_complex("ZII")
    p0_hits = 0
    pt0_hits = 0
    empty_Nplus_hits = 0
    m1_hits = 0
    big_eloc_nonempty_hits = 0
    configs_b2 = [
        (0.0, 0.0, 1.0),   # pure |+> -> empty N_+ = 0 regardless of sign flip!
        (0.0, 0.3, 0.7),   # empty N_+ when m_raw >= 0 (no sign flip), nonzero when flipped!
        (0.4, 0.1, 0.5),
        (0.7, 0.0, 0.3),
        (0.95, 0.0, 0.05),
    ]

    def _verify_b2_sample(psi_b, psi_t_std, sigA_b, cfg):
        nonlocal p0_hits, pt0_hits, empty_Nplus_hits, m1_hits, big_eloc_nonempty_hits
        rA_b = reduced_dm(psi_b, 3, [0])
        e_loc = trace_dist_herm(rA_b, sigA_b)
        # Uhlmann alignment on E (unitarily equivalent on E to Appendix B.1's Schmidt-support HJW construction)
        W_E, psi_t_opt = uhlmann_align_E(psi_b, psi_t_std, 2, 4)
        ov_opt = abs(dot(psi_b, psi_t_opt))
        det_r = det_2x2_cauchy_binet(psi_b, 4)
        det_s = det_2x2_cauchy_binet(psi_t_std, 4)
        tr_rs = sum(rA_b[i][j] * sigA_b[j][i] for i in range(2) for j in range(2)).real
        fid_cb = sqrt(max(0.0, tr_rs + 2.0 * sqrt(det_r * det_s)))
        assert abs(ov_opt - fid_cb) < 1e-12
        assert ov_opt >= 1.0 - e_loc - 1e-12
        sigA_chk = reduced_dm(psi_t_opt, 3, [0])
        assert max(abs(sigA_chk[i][j] - sigA_b[i][j]) for i in range(2) for j in range(2)) < 1e-12

        m_raw = (rA_b[0][0] - rA_b[1][1]).real
        if m_raw >= 0.0:
            m_b, sgn_P, k_pos = m_raw, 1.0, 0
        else:
            m_b, sgn_P, k_pos = -m_raw, -1.0, 1
        if abs(m_b - 1.0) < 1e-12:
            m1_hits += 1
        has_pos = (cfg[k_pos] > 0.0)
        if has_pos:
            col_k = [W_E[ep][k_pos] for ep in range(4)]
            N_E = [[col_k[ep] * col_k[e].conjugate() for e in range(4)] for ep in range(4)]
            if e_loc > 0.5:
                big_eloc_nonempty_hits += 1
        else:
            empty_Nplus_hits += 1
            N_E = [[0j] * 4 for _ in range(4)]
        F_E = [[2.0 * N_E[ep][e] - (1.0 if ep == e else 0.0) for e in range(4)] for ep in range(4)]
        N_full = [[N_E[r >> 1][c >> 1] if (r & 1) == (c & 1) else 0j for c in range(8)] for r in range(8)]
        F_full = [[F_E[r >> 1][c >> 1] if (r & 1) == (c & 1) else 0j for c in range(8)] for r in range(8)]
        Pi_pos = [[(1.0 if r == c and ((r & 1) == (0 if sgn_P > 0 else 1)) else 0.0) for c in range(8)] for r in range(8)]
        Pi_neg = [[(1.0 if r == c and ((r & 1) == (1 if sgn_P > 0 else 0)) else 0.0) for c in range(8)] for r in range(8)]
        Npsi = mat_vec(N_full, psi_b)
        Ntpsi = mat_vec(N_full, psi_t_opt)
        p_b = dot(psi_b, Npsi).real
        pt_b = dot(psi_t_opt, Ntpsi).real
        qp_b = dot(psi_b, mat_vec(Pi_pos, Npsi)).real
        qm_b = dot(psi_b, mat_vec(Pi_neg, Npsi)).real
        qp_t = dot(psi_t_opt, mat_vec(Pi_pos, Ntpsi)).real
        qm_t = dot(psi_t_opt, mat_vec(Pi_neg, Ntpsi)).real
        assert abs(pt_b - cfg[k_pos]) < 1e-12
        assert abs(qp_t - pt_b) < 1e-12 and abs(qm_t) < 1e-12
        assert abs((qp_b + qm_b) - p_b) < 1e-13
        if p_b < 1e-14:
            p0_hits += 1
        if pt_b < 1e-14:
            pt0_hits += 1
        # Genuine 8x8 matrix-vector expectation check + full 3-term Hellinger + intermediate steps + Eq. (B2)
        Fpsi_b = mat_vec(F_full, psi_b)
        PFpsi_b = [sgn_P * val for val in mat_vec(Z0_3q, Fpsi_b)]
        conn_mat = dot(psi_b, PFpsi_b).real - m_b * dot(psi_b, Fpsi_b).real
        conn_formula = 2.0 * (1.0 - m_b) * qp_b - 2.0 * (1.0 + m_b) * qm_b
        assert abs(conn_mat - conn_formula) < 1e-12
        r_hell = (sqrt(max(0.0, qp_b)) - sqrt(max(0.0, pt_b))) ** 2
        hell_full = r_hell + qm_b + (sqrt(max(0.0, 1.0 - p_b)) - sqrt(max(0.0, 1.0 - pt_b))) ** 2
        assert hell_full <= 2.0 * e_loc + 1e-12
        assert pt_b >= m_b - 2.0 * e_loc - 1e-12
        assert qp_b >= a_opt * pt_b - (a_opt / (1.0 - a_opt)) * r_hell - 1e-12
        d_b = min(m_b, 1.0 - m_b)
        assert sqrt(2.0) * d_b * (1.0 - d_b) <= conn_mat + c_lin * e_loc + 1e-12

    for seed_idx, seed_b2 in enumerate((2028, 297)):
        rng_b2 = Random(seed_b2)
        for cfg in configs_b2:
            psi_t_std = [0j] * 8
            for k, (w_k, (_, sk)) in enumerate(zip(cfg, stabA_1q)):
                if w_k > 0:
                    psi_t_std[0 | (k << 1)] += sqrt(w_k) * sk[0]
                    psi_t_std[1 | (k << 1)] += sqrt(w_k) * sk[1]
            sigA_b = reduced_dm(psi_t_std, 3, [0])
            for trial in range(40):
                if seed_idx == 0 and trial == 0:
                    psi_b = [0j] * 8
                    psi_b[4] = cos(0.3)
                    psi_b[5] = sin(0.3)
                elif seed_idx == 0 and trial == 1:
                    psi_b = list(psi_t_std)  # deterministic reference (e_loc = 0)
                elif seed_idx == 1 and trial == 0:
                    psi_b = [1.0 + 0j] + [0j] * 7  # deterministic m = 1 state
                elif seed_idx == 1 and trial == 1:
                    psi_b = [0j, 1.0 + 0j] + [0j] * 6  # deterministic |100> (triggers e_loc > 0.5 with nonempty N_+ on cfg=(0.4,0.1,0.5), e_loc ~ 0.6964)
                else:
                    th_b = rng_b2.choice((0.005, 0.02, 0.08, 0.25))
                    rv = [complex(rng_b2.gauss(0, 1), rng_b2.gauss(0, 1)) for _ in range(8)]
                    ov = dot(psi_t_std, rv)
                    perp = [rv[i] - ov * psi_t_std[i] for i in range(8)]
                    nrm = sqrt(dot(perp, perp).real)
                    perp = [z / nrm for z in perp]
                    psi_b = [cos(th_b) * a + sin(th_b) * b for a, b in zip(psi_t_std, perp)]
                _verify_b2_sample(psi_b, psi_t_std, sigA_b, cfg)
    assert p0_hits >= 50 and pt0_hits >= 50 and empty_Nplus_hits >= 50
    assert m1_hits >= 5 and big_eloc_nonempty_hits >= 1

    # Hard SVD & Cauchy-Binet stress regressions on cfg=(0.4, 0.1, 0.5):
    # rank-1 (8,1)/sqrt(65), rank-2 (11,7,0,7)/sqrt(219), tiny-det (sqrt(1-1e-16),0,0,1e-8j), and seed 39!
    cfg_st = (0.4, 0.1, 0.5)
    psi_t_st = [0j] * 8
    for k, (w_k, (_, sk)) in enumerate(zip(cfg_st, stabA_1q)):
        psi_t_st[0 | (k << 1)] += sqrt(w_k) * sk[0]
        psi_t_st[1 | (k << 1)] += sqrt(w_k) * sk[1]
    sigA_st = reduced_dm(psi_t_st, 3, [0])
    stress_vecs = [
        [8.0 / sqrt(65.0) + 0j, 1.0 / sqrt(65.0) + 0j] + [0j] * 6,
        [11.0 / sqrt(219.0) + 0j, 7.0 / sqrt(219.0) + 0j, 0j, 7.0 / sqrt(219.0) + 0j] + [0j] * 4,
        [sqrt(1.0 - 1e-16) + 0j, 0j, 0j, 1e-8j] + [0j] * 4,
    ]
    for sv in stress_vecs:
        _verify_b2_sample(sv, psi_t_st, sigA_st, cfg_st)
    rng_39 = Random(39)
    for _ in range(20):
        th_39 = rng_39.choice((0.005, 0.02, 0.08, 0.25))
        rv = [complex(rng_39.gauss(0, 1), rng_39.gauss(0, 1)) for _ in range(8)]
        ov = dot(psi_t_st, rv)
        perp = [rv[i] - ov * psi_t_st[i] for i in range(8)]
        nrm = sqrt(dot(perp, perp).real)
        perp = [z / nrm for z in perp]
        _verify_b2_sample([cos(th_39) * a + sin(th_39) * b for a, b in zip(psi_t_st, perp)], psi_t_st, sigA_st, cfg_st)

    # Negative/positive control: environment label-swap (0 <-> 1) preserves rho_A (e_loc = 0)
    # yet unaligned POVM yields q_- = 0.1 > 0 and FAILS Eq. (B2) (LHS ~ 0.297 > RHS = -0.26),
    # whereas Uhlmann alignment restores |<Psi|Psi_opt>| = 1, q_- = 0, and PASSES Eq. (B2) (RHS = 0.56)!
    psi_sw = list(psi_t_st)
    for a in (0, 1):
        psi_sw[a | (0 << 1)], psi_sw[a | (1 << 1)] = psi_sw[a | (1 << 1)], psi_sw[a | (0 << 1)]
    rA_sw = reduced_dm(psi_sw, 3, [0])
    assert trace_dist_herm(rA_sw, sigA_st) < 1e-14
    m_sw = (rA_sw[0][0] - rA_sw[1][1]).real
    d_sw = min(m_sw, 1.0 - m_sw)
    lhs_sw = sqrt(2.0) * d_sw * (1.0 - d_sw)
    qp_un, qm_un = abs(psi_sw[0 | (0 << 1)]) ** 2, abs(psi_sw[1 | (0 << 1)]) ** 2
    assert abs(qm_un - 0.1) < 1e-14
    conn_un = 2.0 * (1.0 - m_sw) * qp_un - 2.0 * (1.0 + m_sw) * qm_un
    assert lhs_sw > conn_un + 0.5  # unaligned strictly VIOLATES Eq. (B2) at e_loc = 0!
    _verify_b2_sample(psi_sw, psi_t_st, sigA_st, cfg_st)  # Uhlmann-aligned strictly PASSES Eq. (B2)!

    rng = Random(2026)
    paulis2 = [pauli_matrix_complex("".join(s)) for s in product("IXYZ", repeat=2)]
    for _ in range(20):
        coeffs = [rng.gauss(0, 1) for _ in range(16)]
        H_loc = [[0j] * 4 for _ in range(4)]
        for c, P in zip(coeffs, paulis2):
            mat_add_scaled(H_loc, P, c)
        ev, _ = jacobi_hermitian(H_loc)
        op_norm = max(abs(x) for x in ev)
        l1_nonid = sum(abs(c) for c in coeffs[1:])
        assert sqrt(sum(c * c for c in coeffs)) <= op_norm + 1e-11
        assert l1_nonid <= sqrt(15.0) * op_norm + 1e-11 <= 4.0 * op_norm + 1e-11

    ps = [(0, x, z) for x, z in product(range(8), repeat=2)]
    gen = [string("XXI"), string("ZZI")]
    assert not anti(*gen)
    L = {label(p, 3) for p in [I, *gen, mul(*gen)]}
    perp = [q for q in ps if not syndrome(q, gen)]
    assert len(perp) == 16 and len(L) == 4
    multipliers = []
    for p in ps:
        avg = F(sum((-1) ** anti(p, q) for q in perp), len(perp))
        assert avg == int(label(p, 3) in L)
        multipliers.append(avg)
    assert Counter(multipliers) == {0: 60, 1: 4}
    return "m-cen HJW (<F>=0.2), Uhlmann-aligned F=2N_+-I (4+6s2) Eq.(B2) (400 checks, seeds 2028/297 + swap), Parseval l1, 64 L^perp"


def approx_rigidity_band_and_twirl():
    """Group 3: Verify Theorem 2 mechanisms:
    (a) Mechanism check on n=6 perturbed 1D cluster model computing the ACTUAL L^perp-twirled
        density matrix sigma_n (eps_ref measures trace distance on A=[0,1,5] to unperturbed sigma_A);
    (b) 3-qubit XXX Heisenberg chain in exact-degenerate (Delta_b=0) and quasi-degenerate band
        (Delta_b>0) regimes with eigenspace-grouped a_E, explicit R_band verifying Eq. (B9),
        and hard non-vacuity assertions;
    (c) Small-field matching-perturbed 2D toric code Theorem 2 linear window check with (4+6*sqrt(2))
        and O(R*lam) at R=1000, 1200 and lam=1e-7."""
    n = 6
    dim = 1 << n
    H0 = [[0.0] * dim for _ in range(dim)]
    for i in range(n):
        im, ip = (i - 1) % n, (i + 1) % n
        for k in range(dim):
            H0[k][k] += 0.5
        mat_add_scaled(H0, pauli_matrix_real(1 << i, (1 << im) | (1 << ip), n), -0.5)
    ev0, ec0 = jacobi_symmetric(H0)
    assert abs(ev0[0]) < 1e-12 and ev0[1] > 0.99
    psi0 = [ec0[r][0] for r in range(dim)]
    A = [0, 1, 5]
    sigma_A = reduced_dm(psi0, n, A)

    cluster_gens = [(1 << i, (1 << ((i - 1) % n)) | (1 << ((i + 1) % n))) for i in range(n)]
    L_elems = [(0, 0)]
    for xm, zm in cluster_gens:
        L_elems = L_elems + [(x ^ xm, z ^ zm) for x, z in L_elems]
    assert len(set(L_elems)) == 64

    eps_records = []
    for lam in (0.08, 0.15):
        H = [list(row) for row in H0]
        for i in range(n):
            mat_add_scaled(H, pauli_matrix_real(0, 1 << i, n), -lam)
        evals, evecs = jacobi_symmetric(H)
        E0, gap = evals[0], evals[1] - evals[0]
        assert gap > 0.5
        psi = [evecs[r][0] for r in range(dim)]
        rho_A = reduced_dm(psi, n, A)
        diff_A = [[rho_A[i][j] - sigma_A[i][j] for j in range(len(rho_A))] for i in range(len(rho_A))]
        eps_ref = 0.5 * trace_norm_sym(diff_A)  # upper bound on D_tr(rho_A, STAB_3) via reference sigma_A
        fid = uhlmann_fidelity_sym(rho_A, sigma_A)
        assert 1.0 - fid <= eps_ref + 1e-11
        assert sqrt(max(0.0, 1.0 - fid * fid)) <= sqrt(2.0 * eps_ref) + 1e-11

        eta_actual = 0.0
        large_count = 0
        for i in range(n):
            im, ip = (i - 1) % n, (i + 1) % n
            for xm, zm in ((1 << i, (1 << im) | (1 << ip)), (0, 1 << i)):
                P = pauli_matrix_real(xm, zm, n)
                val = dot(psi, mat_vec(P, psi))
                eta_actual = max(eta_actual, min(abs(val), abs(val - 1.0), abs(val + 1.0)))
                if abs(val) >= 1.0 / sqrt(2.0):
                    large_count += 1
        assert eta_actual < 1.0 - 1.0 / sqrt(2.0) and large_count == 6

        sigma_n = [[0.0] * dim for _ in range(dim)]
        inv_L = 1.0 / len(L_elems)
        for xm, zm in L_elems:
            qpsi = [(-1.0 if (popcount((r ^ xm) & zm) % 2) else 1.0) * psi[r ^ xm] for r in range(dim)]
            for r in range(dim):
                qr = qpsi[r]
                if qr:
                    row = sigma_n[r]
                    for c in range(dim):
                        row[c] += qr * qpsi[c] * inv_L
        assert abs(sum(sigma_n[r][r] for r in range(dim)) - 1.0) < 1e-12
        for i in range(n):
            im, ip = (i - 1) % n, (i + 1) % n
            K = pauli_matrix_real(1 << i, (1 << im) | (1 << ip), n)
            Z = pauli_matrix_real(0, 1 << i, n)
            k_psi = dot(psi, mat_vec(K, psi))
            k_sig = sum(K[r][c] * sigma_n[c][r] for r in range(dim) for c in range(dim))
            z_sig = sum(Z[r][c] * sigma_n[c][r] for r in range(dim) for c in range(dim))
            assert abs(k_sig - k_psi) < 1e-12 and abs(z_sig) < 1e-12
        E_twirl = sum(H[r][c] * sigma_n[c][r] for r in range(dim) for c in range(dim))
        assert 0.0 <= E_twirl - E0 <= (0.5 + lam) * n * eta_actual + 1e-10
        eps_records.append((lam, round(eps_ref, 4), round(eta_actual, 4), round(E_twirl - E0, 4)))

    # Note: P_mat = ZII is a single-qubit mechanism test (not one of the two-body XXX Hamiltonian terms).
    band_records = []
    d3 = 8
    P_mat = pauli_matrix_complex("ZII")
    F_mat = [[0j] * d3 for _ in range(d3)]
    mat_add_scaled(F_mat, pauli_matrix_complex("IIZ"), cos(0.7))
    mat_add_scaled(F_mat, pauli_matrix_complex("IIY"), sin(0.7))
    fev, _ = jacobi_hermitian(F_mat)
    assert max(abs(x) for x in fev) <= 1.0 + 1e-12

    for label_mode, split in (("exact_deg", 0.0), ("quasi_band", 0.15)):
        H3 = [[0j] * d3 for _ in range(d3)]
        for s in ("XXI", "YYI", "ZZI", "IXX", "IYY", "IZZ"):
            mat_add_scaled(H3, pauli_matrix_complex(s), 1.0)
        if split != 0.0:
            mat_add_scaled(H3, pauli_matrix_complex("IXI"), split)
            mat_add_scaled(H3, pauli_matrix_complex("IYI"), split / 3.0)
        ev3, ec3 = jacobi_hermitian(H3)
        evs = [e - ev3[0] for e in ev3]
        Delta_b = evs[1]
        gap3 = evs[2] - Delta_b
        assert gap3 > 3.5
        if split == 0.0:
            assert abs(Delta_b) < 1e-12
        else:
            assert Delta_b > 0.05
        g0 = [ec3[r][0] for r in range(d3)]
        g1 = [ec3[r][1] for r in range(d3)]
        psi3 = [cos(0.4) * a + sin(0.4) * cmath.exp(0.6j) * b for a, b in zip(g0, g1)] if split == 0.0 else g0
        Gb = [[g0[i] * g0[j].conjugate() + g1[i] * g1[j].conjugate() for j in range(d3)] for i in range(d3)]
        Ppsi = mat_vec(P_mat, psi3)
        Fpsi = mat_vec(F_mat, psi3)
        m = dot(psi3, Ppsi).real
        Pg0, Pg1 = mat_vec(P_mat, g0), mat_vec(P_mat, g1)
        M2 = [[dot(g0, Pg0), dot(g0, Pg1)], [dot(g1, Pg0), dot(g1, Pg1)]]
        m2ev, _ = jacobi_hermitian(M2)
        delta_b = 0.5 * (m2ev[1] - m2ev[0])
        GbPpsi = mat_vec(Gb, Ppsi)
        Delta_psi = [GbPpsi[i] - m * psi3[i] for i in range(d3)]
        norm_Delta = sqrt(dot(Delta_psi, Delta_psi).real)
        assert delta_b > 0.5 and norm_Delta > 0.4 and norm_Delta <= delta_b + 1e-12

        PF_exp = dot(Ppsi, Fpsi)
        F_exp = dot(psi3, Fpsi)
        assert abs(PF_exp.imag) < 1e-12 and abs(F_exp.imag) < 1e-12
        conn = (PF_exp - m * F_exp).real

        def group_eigenspaces(indices):
            groups = []
            for idx in indices:
                e_val = evs[idx]
                vk = [ec3[r][idx] for r in range(d3)]
                amp = dot(Ppsi, vk) * dot(vk, Fpsi)
                if groups and abs(e_val - groups[-1][0]) < 1e-9:
                    groups[-1][1] += amp
                    groups[-1][2].append(vk)
                else:
                    groups.append([e_val, amp, [vk]])
            return groups

        band_groups = group_eigenspaces([0, 1])
        exc_groups = group_eigenspaces(list(range(2, d3)))
        z_band = sum(g[1] for g in band_groups)
        max_aE = max(abs(g[1]) for g in exc_groups)

        assert abs(z_band.imag) > 0.1
        assert max_aE > 0.25
        assert abs(z_band.imag + sum(g[1].imag for g in exc_groups)) < 1e-12
        assert abs(conn - ((z_band - m * F_exp).real + sum(g[1].real for g in exc_groups))) < 1e-12

        alpha = 0.5
        all_groups = [(g[0], g[1]) for g in band_groups] + [(g[0], g[1]) for g in exc_groups]
        N_pts = 4000
        dt = 24.0 / N_pts
        integral = 0j
        for k in range(N_pts):
            t = -12.0 + (k + 0.5) * dt
            ct = 0j
            for w_val, amp in all_groups:
                ct += cmath.exp(-1j * w_val * t) * amp - cmath.exp(1j * w_val * t) * amp.conjugate()
            integral += exp(-alpha * t * t) * (ct / t) * dt
        filtered = (1j / (2.0 * pi)) * integral
        exact_filtered = sum(erf(w_val / (2.0 * sqrt(alpha))) * amp.real for w_val, amp in all_groups)
        err = abs(filtered.real - exact_filtered)
        assert abs(exact_filtered) > 0.05
        assert err < 1e-14

        R_band = [[0j] * d3 for _ in range(d3)]
        for w_val, _, vecs in band_groups:
            r_w = 1.0 - erf(w_val / (2.0 * sqrt(alpha)))
            assert 0.0 < r_w <= 1.0 + 1e-15
            for v in vecs:
                for i in range(d3):
                    for j in range(d3):
                        R_band[i][j] += r_w * v[i] * v[j].conjugate()
        evRb, _ = jacobi_hermitian(R_band)
        assert min(evRb) >= -1e-12 and max(evRb) <= 1.0 + 1e-12
        band_res = dot(Delta_psi, mat_vec(R_band, Fpsi)).real
        exc_res = sum((1.0 - erf(g[0] / (2.0 * sqrt(alpha)))) * g[1].real for g in exc_groups)
        assert abs((conn - exact_filtered) - (band_res + exc_res)) < 1e-12
        assert abs(band_res) <= delta_b + 1e-12
        assert abs(conn - exact_filtered) <= delta_b + exp(-gap3 * gap3 / (4.0 * alpha)) + 1e-10
        band_records.append(
            f"{label_mode}(Db={Delta_b:.3f},ImZ={z_band.imag:.3f},maxA={max_aE:.3f},err<1e-14)"
        )

    # Small-field matching-perturbed 2D toric code Theorem 2 linear window check (R=1000, 1200; lam=1e-7)
    # Using tightened (4 + 6*sqrt(2)) and sharper O(R*lam) bound e_R <= (2R+3)*lam/2:
    # After stripping L^2 I, w=4, D=5, J=max(1/2, lam)=1/2; strictly beats exact maximally mixed baseline > 0.5!
    w_tc, D_tc, J_tc, lam_tc = 4, 5, 0.5, 1e-7
    g_tc = 2.0 * (sqrt(1.0 + lam_tc * lam_tc) - lam_tc)
    v0_tc = 2.0 * J_tc * max(1, w_tc * D_tc)
    v_tc = 1.0 + exp(1.0) * v0_tc
    C_tc = 2.0 * w_tc / pi + 1.0 + 4.0 * v_tc / (pi * g_tc)
    mu_tc = min(0.5, g_tc / (4.0 * v_tc))
    d0_tc = 1.0 - 1.0 / sqrt(2.0)
    c_lin_tc = 4.0 + 6.0 * sqrt(2.0)
    thresh_lin = d0_tc / c_lin_tc
    thresh_old = (d0_tc / (4.0 * sqrt(2.0))) ** 2
    assert abs(thresh_lin - (4.0 * sqrt(2.0) - 5.0) / 28.0) < 1e-15
    assert abs(thresh_lin / thresh_old - 16.0 * (2.0 * sqrt(2.0) + 1.0) / 7.0) < 1e-12
    mm_excess = (lam_tc * lam_tc) / (4.0 * (sqrt(1.0 + lam_tc * lam_tc) + 1.0))
    assert mm_excess > 0.0  # exact maximally mixed energy-density gap is 0.5 + mm_excess > 0.5
    eR_1000 = (2 * 1000 + 3) * lam_tc / 2.0
    B_1000 = C_tc * exp(-mu_tc * 1000) + c_lin_tc * eR_1000
    assert B_1000 < 5.90e-3 < d0_tc
    edens_1000 = (1 << w_tc) * J_tc * D_tc * B_1000
    assert edens_1000 < 0.236 < 0.5
    eR_1200 = (2 * 1200 + 3) * lam_tc / 2.0
    B_1200 = C_tc * exp(-mu_tc * 1200) + c_lin_tc * eR_1200
    assert (1 << w_tc) * J_tc * D_tc * B_1200 < 0.091 < 0.5

    return f"n=6 actual twirl {eps_records}; XXX filter {', '.join(band_records)}; TC R=1000 lam=1e-7 40*B_R={edens_1000:.4f}<0.5"


def solvable_perturbed_toric_code():
    """Group 4: Verify matching-perturbed 2D toric code: 2x2 torus (n=8) full 256-dimensional spectrum,
    explicit U(-theta) mapping & star-syndrome orthogonality overlap cos^2(theta/2) across all 4
    homological sectors + logical-|T> & exact Hamiltonian-Pauli detection (delta_b=0), L=2,R=1
    logical-|T> no-wrap boundary witness, L=30 geometry checks (q_R <= (2R+3)^2 across 5 support types
    & individual diamond stars m_R >= 2M^2+2M+1 >= floor((R+1)/2)^2), collective coherent dual witness W
    (full 2^m spectrum & all 6/60/1080 pure stabilizers, m=1,2,3), and exhaustive stabilizer-fidelity
    multiplicativity on |theta>^{otimes m} (m=1,2,3: 6/60/1080)."""
    n = 8
    dim = 1 << n

    def h_idx(x, y):
        return (x % 2) + 2 * (y % 2)

    def v_idx(x, y):
        return 4 + (x % 2) + 2 * (y % 2)

    plaq_masks = [
        (1 << h_idx(x, y)) | (1 << h_idx(x, y + 1)) | (1 << v_idx(x, y)) | (1 << v_idx(x + 1, y))
        for x in range(2) for y in range(2)
    ]
    star_masks = {
        (x, y): (1 << h_idx(x, y)) | (1 << h_idx(x - 1, y)) | (1 << v_idx(x, y)) | (1 << v_idx(x, y - 1))
        for x in range(2) for y in range(2)
    }
    M_edges = [h_idx(0, 0), h_idx(0, 1)]
    lam = 0.4
    theta = atan(lam)
    c_th, s_th = cos(theta), sin(theta)

    # Partition ALL 256 computational basis states into the 8 commuting B_p syndrome sectors (8 x 32 = 256)
    plaq_sectors = {}
    for z in range(dim):
        syn = tuple(popcount(z & pm) % 2 for pm in plaq_masks)
        plaq_sectors.setdefault(syn, []).append(z)
    assert len(plaq_sectors) == 8 and all(len(v) == 32 for v in plaq_sectors.values())

    all_evals = []
    z_good = None
    star_mats = None
    Z_mats = None
    H_sub = None
    ecs_good = None
    for syn, basis in plaq_sectors.items():
        b_map = {z: i for i, z in enumerate(basis)}
        plaq_energy = float(sum(syn))  # sum_p (1 - B_p)/2
        H_sec = [[2.0 + plaq_energy if i == j else 0.0 for j in range(32)] for i in range(32)]
        s_mats = {}
        for xy, xm in star_masks.items():
            S = [[0.0] * 32 for _ in range(32)]
            for i, z in enumerate(basis):
                S[b_map[z ^ xm]][i] = 1.0
            mat_add_scaled(H_sec, S, -0.5)
            s_mats[xy] = S
        z_mats = {}
        for e in M_edges:
            Zm = [[0.0] * 32 for _ in range(32)]
            for i, z in enumerate(basis):
                Zm[i][i] = -1.0 if ((z >> e) & 1) else 1.0
            mat_add_scaled(H_sec, Zm, -lam)
            z_mats[e] = Zm
        ev_s, ec_s = jacobi_symmetric(H_sec)
        all_evals.extend(ev_s)
        if syn == (0, 0, 0, 0):
            z_good, star_mats, Z_mats, H_sub, ecs_good = basis, s_mats, z_mats, H_sec, ec_s

    all_evals.sort()
    assert len(all_evals) == 256
    expected_E0 = -(sqrt(1.0 + lam * lam) - 1.0) * (n / 4.0)
    expected_gap = min(2.0, 2.0 * (sqrt(1.0 + lam * lam) - lam))
    assert all(abs(all_evals[k] - expected_E0) < 1e-11 for k in range(4))
    assert abs((all_evals[4] - all_evals[0]) - expected_gap) < 1e-11

    G4 = [[ecs_good[r][k] for r in range(32)] for k in range(4)]
    for S in star_mats.values():
        for a in range(4):
            Sa = mat_vec(S, G4[a])
            for b in range(4):
                assert abs(dot(G4[b], Sa) - (c_th if a == b else 0.0)) < 1e-11
    for Zm in Z_mats.values():
        for a in range(4):
            Za = mat_vec(Zm, G4[a])
            for b in range(4):
                assert abs(dot(G4[b], Za) - (s_th if a == b else 0.0)) < 1e-11

    # Verify U(-theta) maps ALL 4 homological sectors of the unperturbed toric code GS onto H_sub's GS
    sectors = {}
    for i, z in enumerate(z_good):
        key = (
            (popcount(z & ((1 << h_idx(0, 0)) | (1 << h_idx(1, 0)))) % 2),
            (popcount(z & ((1 << v_idx(0, 0)) | (1 << v_idx(0, 1)))) % 2),
        )
        sectors.setdefault(key, []).append(i)
    assert len(sectors) == 4 and all(len(v) == 8 for v in sectors.values())
    for idxs in sectors.values():
        psi_tc_sec = [1.0 / sqrt(8.0) if i in idxs else 0.0 for i in range(32)]
        assert abs(dot(psi_tc_sec, mat_vec(H_sub, psi_tc_sec))) < 1e-12
        psi_rot = list(psi_tc_sec)
        for y_idx, e in enumerate(M_edges):
            Av = star_mats[(0, y_idx)]
            Ze = Z_mats[e]
            AvZe_psi = mat_vec(Av, mat_vec(Ze, psi_rot))
            psi_rot = [cos(theta / 2.0) * a - sin(theta / 2.0) * b for a, b in zip(psi_rot, AvZe_psi)]
        H_psi_rot = mat_vec(H_sub, psi_rot)
        res_rot = sqrt(sum((H_psi_rot[i] - expected_E0 * psi_rot[i]) ** 2 for i in range(32)))
        assert res_rot < 1e-12
        # Verify exact star-syndrome orthogonality overlap <psi^TC | U(-theta) | psi^TC> = cos^2(theta/2)
        assert abs(dot(psi_tc_sec, psi_rot) - (cos(theta / 2.0) ** 2)) < 1e-12

    s1 = [cos(theta / 2.0), sin(theta / 2.0)]
    for m_q in (1, 2, 3):
        stabs = pure_stab_states(m_q)
        prod_vec = [1.0 + 0j]
        for _ in range(m_q):
            prod_vec = [a * b for b in s1 for a in prod_vec]
        max_fid = max(abs(dot(s, prod_vec)) ** 2 for s in stabs)
        bound = ((1.0 + c_th) / 2.0) ** m_q
        assert abs(max_fid - bound) < 1e-12

    # Exhaustive verification of collective coherent dual witness W on ALL 6/60/1080 pure stabilizer states (m=1,2,3)
    # including COMPLETE 2^m eigenvalue spectrum with multiplicities!
    for m_w in (1, 2, 3):
        dim_w = 1 << m_w
        W_coh = [[0j] * dim_w for _ in range(dim_w)]
        inv_sm = 1.0 / sqrt(m_w)
        for i_w in range(m_w):
            ei = 1 << i_w
            W_coh[0][ei] += inv_sm
            W_coh[ei][0] += inv_sm
            W_coh[ei][ei] -= 2.0 * inv_sm
        ev_w, _ = jacobi_hermitian(W_coh)
        expected_spec = sorted(
            [-sqrt(1.0 + 1.0 / m_w) - inv_sm, sqrt(1.0 + 1.0 / m_w) - inv_sm]
            + ([-2.0 * inv_sm] * (m_w - 1))
            + ([0.0] * (dim_w - m_w - 1))
        )
        assert len(ev_w) == len(expected_spec)
        assert max(abs(a - b) for a, b in zip(ev_w, expected_spec)) < 1e-12
        stabs_w = pure_stab_states(m_w)
        assert max(dot(st, mat_vec(W_coh, st)).real for st in stabs_w) <= 1e-12
        for lam_w in (0.01, 0.2, 0.4, 1.0):
            th_w = atan(lam_w)
            cw, sw = cos(th_w / 2.0), sin(th_w / 2.0)
            pvec = [1.0 + 0j]
            for _ in range(m_w):
                pvec = [a * b for b in (cw, sw) for a in pvec]
            exp_w = dot(pvec, mat_vec(W_coh, pvec)).real
            assert abs(exp_w - 2.0 * sqrt(m_w) * sw * (cw - sw) * (cw ** (2 * m_w - 2))) < 1e-12

    # Explicit L=2, R=1 logical-|T> boundary witness proving why a no-wrap / local-correctability
    # size condition (such as L > 4R + 8) is needed in Appendix D.4(c):
    # At L=2, R=1, B_1(A_v) and B_1(B_p) cover all 8 qubits, whereas |B_1({e})| = 7.
    adj_2 = {e: set() for e in range(8)}
    for m_bits in list(star_masks.values()) + plaq_masks:
        clq = {e for e in range(8) if (m_bits >> e) & 1}
        for e in clq:
            adj_2[e].update(clq)
    b1_star = set().union(*(adj_2[e] for e in range(8) if (star_masks[(0, 0)] >> e) & 1))
    b1_plaq = set().union(*(adj_2[e] for e in range(8) if (plaq_masks[0] >> e) & 1))
    b1_edge = set(adj_2[M_edges[0]])
    assert len(b1_star) == 8 and len(b1_plaq) == 8 and len(b1_edge) == 7
    # Build logical |T> x |0> in the 4D unperturbed ground space (sectors (0,0) and (1,0))
    vec_00 = [1.0 / sqrt(8.0) + 0j if i in sectors[(0, 0)] else 0j for i in range(32)]
    vec_10 = [1.0 / sqrt(8.0) + 0j if i in sectors[(1, 0)] else 0j for i in range(32)]
    psi_T_tc = [(a + cmath.exp(1j * pi / 4.0) * b) / sqrt(2.0) for a, b in zip(vec_00, vec_10)]
    # Logical Z1 = Z_{h(0,0)} Z_{h(1,0)} (distinguishes sector bit 0);
    # Dual logical X1 = X_{h(0,0)} X_{h(0,1)} commutes with all plaquettes and flips sector bit 0
    x1_mask = (1 << h_idx(0, 0)) | (1 << h_idx(0, 1))
    z1_mask = (1 << h_idx(0, 0)) | (1 << h_idx(1, 0))
    z2_mask = (1 << v_idx(0, 0)) | (1 << v_idx(0, 1))
    assert all(popcount(x1_mask & pm) % 2 == 0 for pm in plaq_masks)
    assert popcount(x1_mask & z1_mask) % 2 == 1 and popcount(x1_mask & z2_mask) % 2 == 0
    b_map_good = {z: i for i, z in enumerate(z_good)}
    # Verify <psi_T_tc | (X1_L + Y1_L)/sqrt(2) | psi_T_tc> = 1 where Y1_L = i X1_L Z1_L
    exp_X1 = sum(psi_T_tc[b_map_good[z ^ x1_mask]].conjugate() * psi_T_tc[i] for i, z in enumerate(z_good)).real
    exp_Y1 = sum(
        psi_T_tc[b_map_good[z ^ x1_mask]].conjugate()
        * (1j * (-1.0 if (popcount(z & z1_mask) % 2) else 1.0))
        * psi_T_tc[i]
        for i, z in enumerate(z_good)
    ).real
    assert abs((exp_X1 + exp_Y1) / sqrt(2.0) - 1.0) < 1e-12
    # Apply U(-theta_small) at lam_small = 1e-3: certified distance on B_1(A_v) (all 8 qubits) exceeds 5*lam/2 = 0.0025!
    lam_sm = 1e-3
    th_sm = atan(lam_sm)
    psi_T_rot = list(psi_T_tc)
    for y_idx, e in enumerate(M_edges):
        Av = star_mats[(0, y_idx)]
        Ze = Z_mats[e]
        AvZe_psi = mat_vec(Av, mat_vec(Ze, psi_T_rot))
        psi_T_rot = [cos(th_sm / 2.0) * a - sin(th_sm / 2.0) * b for a, b in zip(psi_T_rot, AvZe_psi)]
    exp_X1_r = sum(psi_T_rot[b_map_good[z ^ x1_mask]].conjugate() * psi_T_rot[i] for i, z in enumerate(z_good)).real
    exp_Y1_r = sum(
        psi_T_rot[b_map_good[z ^ x1_mask]].conjugate()
        * (1j * (-1.0 if (popcount(z & z1_mask) % 2) else 1.0))
        * psi_T_rot[i]
        for i, z in enumerate(z_good)
    ).real
    # Also verify exact star-syndrome orthogonality overlap <psi_T_tc | U(-theta_small) | psi_T_tc> = cos^2(theta_small/2)
    assert abs(dot(psi_T_tc, psi_T_rot) - (cos(th_sm / 2.0) ** 2)) < 1e-12
    # Since W_L = (X1_L + Y1_L)/sqrt(2) has ||W_L|| = 1 and max_{stab} <W_L> = 1/sqrt(2), D_tr >= (<W_L> - 1/sqrt(2))/2
    d_T_lb = 0.5 * ((exp_X1_r + exp_Y1_r) / sqrt(2.0) - 1.0 / sqrt(2.0))
    assert abs(((exp_X1_r + exp_Y1_r) / sqrt(2.0)) - 1.0 / (1.0 + lam_sm * lam_sm)) < 1e-12
    assert d_T_lb > 0.145 > 5.0 * lam_sm / 2.0  # exceeds (2R+3)*lam/2 = 0.0025 by 58.6x!

    # Verify q_R <= (2R+3)^2 (all 5 support types incl. odd-column plaquette) and diamond-subset lower bound
    # m_R >= 2M^2+2M+1 >= floor((R+1)/2)^2 >= R^2/4 (checking EVERY diamond star individually!) on L=30 torus (R=1..5)
    L_big = 30
    def star_e(x, y):
        return {("h", x % L_big, y % L_big), ("h", (x - 1) % L_big, y % L_big),
                ("v", x % L_big, y % L_big), ("v", x % L_big, (y - 1) % L_big)}
    def plaq_e(x, y):
        return {("h", x % L_big, y % L_big), ("h", x % L_big, (y + 1) % L_big),
                ("v", x % L_big, y % L_big), ("v", (x + 1) % L_big, y % L_big)}
    adj_tc = {}
    for x in range(L_big):
        for y in range(L_big):
            for clq in (star_e(x, y), plaq_e(x, y)):
                for e1 in clq:
                    adj_tc.setdefault(e1, set()).update(clq)
    m_stars_big = [star_e(2 * j, y) for j in range(L_big // 2) for y in range(L_big)]
    even_stars_big = [star_e(2 * j, 2 * k) for j in range(L_big // 2) for k in range(L_big // 2)]
    assert len(set().union(*even_stars_big)) == 4 * len(even_stars_big)  # pairwise disjoint
    for R_tc in range(1, 6):
        for X_src in (star_e(0, 0), star_e(1, 0), plaq_e(0, 0), plaq_e(1, 0), {("h", 0, 0)}):
            cur = set(X_src)
            for _ in range(R_tc):
                nxt = set(cur)
                for e_it in cur:
                    nxt.update(adj_tc[e_it])
                cur = nxt
            q_cnt = sum(1 for st in m_stars_big if st & cur)
            assert q_cnt <= (2 * R_tc + 3) ** 2
            if X_src == {("h", 0, 0)}:
                m_cnt = sum(1 for st in even_stars_big if st.issubset(cur))
                M_diam = (R_tc - 1) // 2
                diam_stars = [
                    star_e(2 * j_d, 2 * k_d)
                    for j_d in range(-M_diam, M_diam + 1)
                    for k_d in range(-M_diam, M_diam + 1)
                    if abs(j_d) + abs(k_d) <= M_diam
                ]
                assert len(diam_stars) == 2 * M_diam * M_diam + 2 * M_diam + 1
                assert all(st.issubset(cur) for st in diam_stars)
                assert m_cnt >= len(diam_stars) >= ((R_tc + 1) // 2) ** 2 >= (R_tc * R_tc) / 4.0

    return (
        f"2x2 torus lam={lam} (256 eigvals, cos^2 overlap): 4-fold E0~{expected_E0:.4f}, gap~{expected_gap:.4f}, "
        f"L=2 R=1 |T> lb={d_T_lb:.4f}>0.0025; q_R & diamond m_R (R=1..5); W_coh & |theta>^m (6/60/1080)"
    )


def gapless_mi_and_flat_spectrum():
    """Group 5: Verify Corollary 1 exact optimal constant c_* = 2/(3 ln(4/3)) with exact 4-qubit
    saturation witness |Psi_{1/2}> (and curve |Psi_p>), non-vacuous jointly O(I_R+eps_R) branch,
    Corollary 2(a) flat-spectrum + anti-flatness + m=3,4 tightness counterexample, Corollary 2(b)
    |X|-independent adaptive Helstrom DPI (Eq. (12b) on 48 states + Eq. (12c) eps_R=0 Holevo/Pinsker
    on 21 states + E=empty), and 1D critical TFIM (n=8,10,12) direct dual RoM > 4/pi."""
    c_opt = 2.0 / (3.0 * log(4.0 / 3.0))

    # 1. Exact 4-qubit saturation witness |Psi_{1/2}> = (|000>_A|0>_E + |Phi+>_{01}|1>_2|1>_E)/sqrt(2)
    #    Qubits: 0=X, 1=B1, 2=B2, 3=E -> A={0,1,2}, E={3}.
    psi_sat = [0j] * 16
    psi_sat[0] = 1.0 / sqrt(2.0)                       # |0000>
    psi_sat[(0 << 0) | (0 << 1) | (1 << 2) | (1 << 3)] = 0.5  # |0011>
    psi_sat[(1 << 0) | (1 << 1) | (1 << 2) | (1 << 3)] = 0.5  # |1111>
    rX_sat = reduced_dm(psi_sat, 4, [0])
    rE_sat = reduced_dm(psi_sat, 4, [3])
    rXE_sat = reduced_dm(psi_sat, 4, [0, 3])
    I_sat = vn_entropy(rX_sat) + vn_entropy(rE_sat) - vn_entropy(rXE_sat)
    m_sat = (rX_sat[0][0] - rX_sat[1][1]).real
    d_sat = min(abs(m_sat), abs(m_sat - 1.0), abs(m_sat + 1.0))
    assert abs(d_sat - 0.5) < 1e-13
    assert abs(I_sat - 0.75 * log(4.0 / 3.0)) < 1e-13
    assert abs(c_opt * I_sat - d_sat) < 1e-13  # EXACT SATURATION!

    # Verify one-parameter family |Psi_p> saturates the entire concave curve I(X:E) = f(p) pointwise
    for p_curve in (0.1, 0.3, 0.5, 0.7, 0.9):
        psi_c = [0j] * 16
        psi_c[0] = sqrt(p_curve)
        psi_c[(0 << 0) | (0 << 1) | (1 << 2) | (1 << 3)] = sqrt((1.0 - p_curve) / 2.0)
        psi_c[(1 << 0) | (1 << 1) | (1 << 2) | (1 << 3)] = sqrt((1.0 - p_curve) / 2.0)
        I_c = (
            vn_entropy(reduced_dm(psi_c, 4, [0]))
            + vn_entropy(reduced_dm(psi_c, 4, [3]))
            - vn_entropy(reduced_dm(psi_c, 4, [0, 3]))
        )
        u_c = 0.5 * (1.0 + p_curve)
        f_p = (-u_c * log(u_c) - (1.0 - u_c) * log(1.0 - u_c)) - (1.0 - p_curve) * log(2.0)
        assert abs(I_c - f_p) < 1e-13

    # 2. Non-vacuous small-I_R check & jointly linear approximate branch 8*(sqrt(I_R)+sqrt(2*eps_ref))^2 + 2*eps_ref
    #    Using the same 4-qubit family |Psi_p> = sqrt(p)|000>_A|0>_E + sqrt(1-p)|Phi+>_{01}|1>_2|1>_E at p=0.01
    #    with explicit stabilizer reference sigma_A (eps_ref = D_tr(rho_A, sigma_A) >= D_tr(rho_A, STAB_3)).
    p_small = 0.01
    psi_sm = [0j] * 16
    psi_sm[0] = sqrt(p_small)
    psi_sm[(0 << 0) | (0 << 1) | (1 << 2) | (1 << 3)] = sqrt((1.0 - p_small) / 2.0)
    psi_sm[(1 << 0) | (1 << 1) | (1 << 2) | (1 << 3)] = sqrt((1.0 - p_small) / 2.0)
    rX_s = reduced_dm(psi_sm, 4, [0])
    rE_s = reduced_dm(psi_sm, 4, [3])
    rXE_s = reduced_dm(psi_sm, 4, [0, 3])
    I_sm = vn_entropy(rX_s) + vn_entropy(rE_s) - vn_entropy(rXE_s)
    m_sm = (rX_s[0][0] - rX_s[1][1]).real
    d_sm = min(abs(m_sm), abs(m_sm - 1.0), abs(m_sm + 1.0))
    assert d_sm > 0.009 and c_opt * I_sm < sqrt(2.0 * I_sm) < 0.2 < 0.5
    assert d_sm <= c_opt * I_sm + 1e-12

    # Tiny perturbation (th_tiny = 0.0015): BOTH branches strictly < 0.35 < 0.5, and jointly linear beats sqrt!
    sigA_sm = reduced_dm(psi_sm, 4, [0, 1, 2])
    rng_t = Random(99)
    rv_t = [complex(rng_t.gauss(0, 1), rng_t.gauss(0, 1)) for _ in range(16)]
    ov_t = dot(psi_sm, rv_t)
    perp_t = [rv_t[i] - ov_t * psi_sm[i] for i in range(16)]
    nrm_t = sqrt(dot(perp_t, perp_t).real)
    perp_t = [x / nrm_t for x in perp_t]
    th_tiny = 0.0015
    psi_sm_p = [cos(th_tiny) * a + sin(th_tiny) * b for a, b in zip(psi_sm, perp_t)]
    rA_p = reduced_dm(psi_sm_p, 4, [0, 1, 2])
    eps_ref_p = trace_dist_herm(rA_p, sigA_sm)  # reference-state distance upper bound on D_tr(rA_p, STAB_3)
    rX_p, rE_p, rXE_p = reduced_dm(psi_sm_p, 4, [0]), reduced_dm(psi_sm_p, 4, [3]), reduced_dm(psi_sm_p, 4, [0, 3])
    I_p = vn_entropy(rX_p) + vn_entropy(rE_p) - vn_entropy(rXE_p)
    m_p = (rX_p[0][0] - rX_p[1][1]).real
    d_p = min(abs(m_p), abs(m_p - 1.0), abs(m_p + 1.0))
    rhs_p1 = sqrt(2.0 * I_p) + 4.0 * sqrt(2.0 * eps_ref_p)
    rhs_p2 = 8.0 * (sqrt(I_p) + sqrt(2.0 * eps_ref_p)) ** 2 + 2.0 * eps_ref_p
    assert eps_ref_p > 1e-4 and rhs_p2 < rhs_p1 < 0.4 < 0.5
    assert d_p <= rhs_p2 + 1e-11

    # Direct step-by-step check of the root-vector L2 Pythagoras chain across 480 4-qubit complex purifications
    # (X={0}, buffer B={1}, A={0,1}, E={2,3}; incl. zero-weight p_x=0 fibers and explicit distinction between
    # purification overlap deficit eps_pur = 1 - |<psi|psi_tilde>| >= 1 - F(rho_A, sigA) and eps_ref >= D_tr(rho_A, STAB)):
    rng = Random(42)
    # 2-qubit stabilizer states on A={0,1}: |00> (x=+1), |10> (x=-1), |Phi+> (x=0 -> maximally mixed on X={0})
    stabA = [
        (1, (1.0 + 0j, 0j, 0j, 0j)),
        (-1, (0j, 1.0 + 0j, 0j, 0j)),
        (0, (1.0 / sqrt(2.0) + 0j, 0j, 0j, 1.0 / sqrt(2.0) + 0j)),
    ]
    weight_configs = (
        (0.005, 0.0, 0.995), (0.01, 0.0, 0.99), (0.015, 0.0, 0.985), (0.02, 0.0, 0.98),
        (0.0, 0.01, 0.99), (0.03, 0.0, 0.97), (0.15, 0.05, 0.80), (0.01, 0.01, 0.98),
    )
    # 8 weight configs x 6 angles x 10 random perturbations = 480 complex purification samples
    # (note: the 80 zero-angle samples correspond to the 8 weight configurations x 10 trials at th=0.0).
    angles = (0.0, 0.0005, 0.001, 0.002, 0.005, 0.02)
    groups = {+1: [0], -1: [1], 0: [2, 3]}
    n_samples = 0
    n_lin_nonvac = 0
    n_px_zero = 0
    for weights in weight_configs:
        psi_tilde = [0j] * 16
        for k, (w_val, (_, sk)) in enumerate(zip(weights, stabA)):
            if w_val > 0:
                for a_bits in range(4):
                    psi_tilde[a_bits | (k << 2)] += sqrt(w_val) * sk[a_bits]
        sigA = reduced_dm(psi_tilde, 4, [0, 1])
        sigX = reduced_dm(psi_tilde, 4, [0])
        mt = (sigX[0][0] - sigX[1][1]).real
        d_mt = min(abs(mt), abs(mt - 1.0), abs(mt + 1.0))
        for th in angles:
            for _ in range(10):
                n_samples += 1
                rand_v = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(16)]
                ov = dot(psi_tilde, rand_v)
                perp = [rand_v[i] - ov * psi_tilde[i] for i in range(16)]
                nrm = sqrt(dot(perp, perp).real)
                perp = [x / nrm for x in perp]
                psi = [cos(th) * a + sin(th) * b for a, b in zip(psi_tilde, perp)]
                eps_pur = max(0.0, 1.0 - abs(dot(psi, psi_tilde)))  # overlap deficit >= 1 - F(rho_A, sigA)
                rA = reduced_dm(psi, 4, [0, 1])
                eps_ref = trace_dist_herm(rA, sigA)
                fid_ref = uhlmann_fidelity_herm(rA, sigA)
                assert 1.0 - fid_ref <= eps_ref + 1e-12
                assert 1.0 - fid_ref <= eps_pur + 1e-12
                rX = reduced_dm(psi, 4, [0])
                rE = reduced_dm(psi, 4, [2, 3])
                rXE = reduced_dm(psi, 4, [0, 2, 3])
                I_XE = vn_entropy(rX) + vn_entropy(rE) - vn_entropy(rXE)
                m = (rX[0][0] - rX[1][1]).real
                d_m = min(abs(m), abs(m - 1.0), abs(m + 1.0))
                qB = {+1: 0.5 * (1.0 + m), -1: 0.5 * (1.0 - m)}
                # Step-by-step verification of q, q_tilde, KL bound, root-L2 triangle, and per-fiber Pythagoras:
                kl_val = 0.0
                d_q_prod_sq = 0.0
                d_qt_q_sq = 0.0
                d_qt_prod_sq = 0.0
                pyth_rhs = 0.0
                for xv, ks in groups.items():
                    px = sum(abs(psi[a_bits | (k << 2)]) ** 2 for k in ks for a_bits in range(4))
                    ptx = sum(abs(psi_tilde[a_bits | (k << 2)]) ** 2 for k in ks for a_bits in range(4))
                    if px < 1e-15:
                        n_px_zero += 1
                    fib_sq = 0.0
                    for b_idx, b_sgn in ((0, +1), (1, -1)):
                        q_bx = sum(abs(psi[b_idx | (b1 << 1) | (k << 2)]) ** 2 for k in ks for b1 in (0, 1))
                        qt_bx = ptx * 0.5 * (1.0 + b_sgn * xv)
                        qp_bx = qB[b_sgn] * px
                        if q_bx > 1e-15 and qp_bx > 1e-15:
                            kl_val += q_bx * log(q_bx / qp_bx)
                        d_q_prod_sq += (sqrt(max(0.0, q_bx)) - sqrt(max(0.0, qp_bx))) ** 2
                        d_qt_q_sq += (sqrt(max(0.0, qt_bx)) - sqrt(max(0.0, q_bx))) ** 2
                        diff_fib = (sqrt(max(0.0, qt_bx)) - sqrt(max(0.0, qp_bx))) ** 2
                        fib_sq += diff_fib
                        d_qt_prod_sq += diff_fib
                    assert fib_sq >= 0.25 * ptx * ((xv - m) ** 2) - 1e-12
                    pyth_rhs += 0.25 * ptx * ((xv - m) ** 2)
                assert d_q_prod_sq <= kl_val + 1e-12 <= I_XE + 1e-11
                assert d_qt_q_sq <= 2.0 * eps_pur + 1e-12
                assert sqrt(d_qt_prod_sq) <= sqrt(d_q_prod_sq) + sqrt(d_qt_q_sq) + 1e-12
                assert pyth_rhs >= 0.125 * d_mt - 1e-12
                b1 = sqrt(max(0.0, 2.0 * I_XE)) + 4.0 * sqrt(2.0 * eps_ref)
                b2 = 8.0 * (sqrt(max(0.0, I_XE)) + sqrt(2.0 * eps_ref)) ** 2 + 2.0 * eps_ref
                assert d_m <= min(b1, b2) + 1e-11
                if b2 < 0.5:
                    n_lin_nonvac += 1
    assert n_samples == 480 and n_px_zero >= 50 and n_lin_nonvac >= 150

    # Explicit nontrivial zero-weight fiber check (p_x = 0 while p_tilde_x > 0, so RHS 0.25*ptx*(x-m)^2 > 0!):
    n_px_zero_nontriv = 0
    for w_pos in (0.05, 0.1, 0.2, 0.3, 0.5):
        psi_t_z = [0j] * 16
        for a_bits in range(4):
            psi_t_z[a_bits | (0 << 2)] = sqrt(w_pos) * stabA[0][1][a_bits]
            psi_t_z[a_bits | (2 << 2)] = sqrt(1.0 - w_pos) * stabA[2][1][a_bits]
        # Set psi supported solely on flag k=2 (so p_{+1} = 0 while p_tilde_{+1} = w_pos > 0!)
        psi_z = [0j] * 16
        for a_bits in range(4):
            psi_z[a_bits | (2 << 2)] = stabA[2][1][a_bits]
        rX_z = reduced_dm(psi_z, 4, [0])
        m_z = (rX_z[0][0] - rX_z[1][1]).real
        qB_z = {+1: 0.5 * (1.0 + m_z), -1: 0.5 * (1.0 - m_z)}
        px_pos = sum(abs(psi_z[a_bits | (0 << 2)]) ** 2 for a_bits in range(4))
        assert px_pos < 1e-15
        fib_pos = sum(
            (sqrt(w_pos * 0.5 * (1.0 + b_sgn)) - sqrt(qB_z[b_sgn] * px_pos)) ** 2
            for b_sgn in (+1, -1)
        )
        rhs_pos = 0.25 * w_pos * ((1.0 - m_z) ** 2)
        assert rhs_pos > 0.01 and fib_pos >= rhs_pos - 1e-12
        n_px_zero_nontriv += 1
    assert n_px_zero_nontriv == 5

    # 3. Corollary 2 flat-spectrum projector & anti-flatness F(rho_X) <= 7 D_tr(rho_X, pi_S) at eta_X=0 and >0
    #    Use p_mix = 0.005 so 7 * d_flat = 0.035 << 0.25 (strictly non-vacuous below universal variance bound 1/4!)
    phi_p = [1.0 / sqrt(2.0), 0.0, 0.0, 1.0 / sqrt(2.0)]
    pi_S = [[phi_p[i] * phi_p[j] for j in range(4)] for i in range(4)]
    paulis2 = [pauli_matrix_complex("".join(s)) for s in product("IXYZ", repeat=2)]
    for p_mix in (0.0, 0.005):
        rho_X = [[(1.0 - p_mix) * phi_p[i] * phi_p[j] + (p_mix if i == j == 1 else 0.0) for j in range(4)] for i in range(4)]
        eta_X = 0.0
        for P in paulis2[1:]:
            val = sum(P[r][c] * rho_X[c][r] for r in range(4) for c in range(4)).real
            eta_X = max(eta_X, min(abs(val), abs(val - 1.0), abs(val + 1.0)))
        assert eta_X < 1.0 - 1.0 / sqrt(2.0)
        d_flat = trace_dist_herm(rho_X, pi_S)
        assert d_flat <= 0.5 * sqrt(15.0) * eta_X + 1e-12
        ev_r, _ = jacobi_hermitian(rho_X)
        anti_flat = sum(l ** 3 for l in ev_r) - (sum(l ** 2 for l in ev_r)) ** 2
        if p_mix > 0.0:
            assert anti_flat > 0.0 and 7.0 * d_flat < 0.05  # strictly non-vacuous (< 1/4)!
        assert -1e-13 <= anti_flat <= 7.0 * d_flat + 1e-12

    # 3b. Corollary 2(a) tightness counterexample rho = (I + U)/2^m for m = 3 and m = 4:
    #     proving single-Pauli discretization alone cannot remove the exponential 2^{|X|} factor!
    v1_m = [[0.5 + 0.5j, 0.5 + 0.5j], [-0.5 + 0.5j, 0.5 - 0.5j]]  # (I + iX + iY + iZ)/2
    # Check v1_m = (I + iX + iY + iZ)/2 explicitly and unitarity
    X1c, Y1c, Z1c = pauli_matrix_complex("X"), pauli_matrix_complex("Y"), pauli_matrix_complex("Z")
    for r in range(2):
        for c in range(2):
            expected_v = 0.5 * ((1.0 if r == c else 0.0) + 1j * (X1c[r][c] + Y1c[r][c] + Z1c[r][c]))
            assert abs(v1_m[r][c] - expected_v) < 1e-14
    for m_ce in (3, 4):
        # Build V = v1^{\otimes (m_ce - 1)}
        V_ce = [[1.0 + 0j]]
        for _ in range(m_ce - 1):
            d_old = len(V_ce)
            V_new = [[0j] * (2 * d_old) for _ in range(2 * d_old)]
            for r1 in range(d_old):
                for c1 in range(d_old):
                    for r2 in range(2):
                        for c2 in range(2):
                            V_new[2 * r1 + r2][2 * c1 + c2] = V_ce[r1][c1] * v1_m[r2][c2]
            V_ce = V_new
        half_d = 1 << (m_ce - 1)
        dim_ce = 1 << m_ce
        U_ce = [[0j] * dim_ce for _ in range(dim_ce)]
        for r in range(half_d):
            for c in range(half_d):
                U_ce[r][half_d + c] = V_ce[r][c]
                U_ce[half_d + r][c] = V_ce[c][r].conjugate()
        # Verify Hermitian, unitary (U^2 = I), traceless
        U2_ce = mat_mul(U_ce, U_ce)
        assert abs(sum(U_ce[i][i] for i in range(dim_ce))) < 1e-13
        assert all(abs(U2_ce[r][c] - (1.0 if r == c else 0.0)) < 1e-12 for r in range(dim_ce) for c in range(dim_ce))
        rho_ce = [[((1.0 if r == c else 0.0) + U_ce[r][c]) / dim_ce for c in range(dim_ce)] for r in range(dim_ce)]
        # Verify ALL 4^m - 1 nonidentity Paulis have |Tr(P rho_ce)| <= 2^{1-m} (and max equals 2^{1-m})
        max_pauli_ce = 0.0
        for p_tup in product("IXYZ", repeat=m_ce):
            p_str = "".join(p_tup)
            if p_str == "I" * m_ce:
                continue
            Pm = pauli_matrix_complex(p_str)
            exp_val = abs(sum(Pm[r][c] * rho_ce[c][r] for r in range(dim_ce) for c in range(dim_ce)))
            if exp_val > max_pauli_ce:
                max_pauli_ce = exp_val
        assert abs(max_pauli_ce - (2.0 ** (1 - m_ce))) < 1e-12
        assert max_pauli_ce < 1.0 - 1.0 / sqrt(2.0)
        # Verify D_tr(rho_ce, I/2^m) = 1/2
        max_mix = [[(1.0 / dim_ce if r == c else 0.0) + 0j for c in range(dim_ce)] for r in range(dim_ce)]
        d_ce = trace_dist_herm(rho_ce, max_mix)
        assert abs(d_ce - 0.5) < 1e-12

    # 3c. Corollary 2(b) |X|-independent adaptive Helstrom DPI collapse (Eq. (12b)) across 48 4-qubit
    #     buffer states (|X|=2: X={0,1}, |A|=3: A={0,1,2}, |E|=1: E={3}), including p'_s=0 zero-weight fibers.
    rng_c2 = Random(2029)
    # 3 pure stabilizer states on A={0,1,2} yielding distinct normalized stabilizer projectors pi_s on X={0,1}:
    # s=0: |000> -> pi_0 = |00><00| (rank 1); s=1: |Phi+>_{01}|1>_2 -> pi_1 = |Phi+><Phi+| (rank 1);
    # s=2: |Phi+>_{02}|0>_1 -> pi_2 = (I/2)_0 x |0><0|_1 (rank 2 stabilizer projector).
    stA3 = [
        [1.0 + 0j if x == 0 else 0j for x in range(8)],  # |000> -> pi_0 = |00><00|
        [1.0 / sqrt(2.0) + 0j if x in (0b100, 0b111) else 0j for x in range(8)],  # |Phi+>_{01}|1>_2 -> pi_1 = |Phi+><Phi+|
        [1.0 / sqrt(2.0) + 0j if x in (0b000, 0b101) else 0j for x in range(8)],  # |Phi+>_{02}|0>_1 -> pi_2 = (I/2)_0 x |0><0|_1
    ]
    pi_list = [reduced_dm(st, 3, [0, 1]) for st in stA3]
    # Verify pairwise discrete separation D_tr(pi_s, pi_t) >= 1/2 for all distinct s != t!
    for s1 in range(3):
        for s2 in range(s1 + 1, 3):
            assert trace_dist_herm(pi_list[s1], pi_list[s2]) >= 0.5 - 1e-12
    # 3 pairs x 4 weights x 4 perturbation angles = 48 4-qubit buffer states (incl. 3 exact p'_0 = 0 fibers)
    c2b_nonvac = 0
    c2b_pprime_zero = 0
    for pair_idx in ((0, 1), (0, 2), (1, 2)):
        s_a, s_b = pair_idx
        for p_w0 in (0.0005, 0.002, 0.01, 0.15):
            ps_c2 = [p_w0, 1.0 - p_w0]
            psi_t_c2 = [0j] * 16
            for e_flag, (pw, s_idx) in enumerate(zip(ps_c2, (s_a, s_b))):
                st_v = stA3[s_idx]
                for a_bits in range(8):
                    psi_t_c2[a_bits | (e_flag << 3)] += sqrt(pw) * st_v[a_bits]
            sigA_c2 = reduced_dm(psi_t_c2, 4, [0, 1, 2])
            for th_c2 in (0.0, 0.0005, 0.002, 0.01):
                if th_c2 == 0.0 and p_w0 == 0.0005:
                    # Exact p'_0 = 0 fiber: psi = |st_b>_A |1>_E
                    psi_c2 = [0j] * 16
                    for a_bits in range(8):
                        psi_c2[a_bits | (1 << 3)] = stA3[s_b][a_bits]
                elif th_c2 == 0.0:
                    psi_c2 = list(psi_t_c2)
                else:
                    rv = [complex(rng_c2.gauss(0, 1), rng_c2.gauss(0, 1)) for _ in range(16)]
                    ov = dot(psi_t_c2, rv)
                    perp = [rv[i] - ov * psi_t_c2[i] for i in range(16)]
                    nrm = sqrt(dot(perp, perp).real)
                    perp = [z / nrm for z in perp]
                    psi_c2 = [cos(th_c2) * a + sin(th_c2) * b for a, b in zip(psi_t_c2, perp)]
                rA_c2 = reduced_dm(psi_c2, 4, [0, 1, 2])
                rX_c2 = reduced_dm(psi_c2, 4, [0, 1])
                rE_c2 = reduced_dm(psi_c2, 4, [3])
                rXE_c2 = reduced_dm(psi_c2, 4, [0, 1, 3])
                I_c2 = max(0.0, vn_entropy(rX_c2) + vn_entropy(rE_c2) - vn_entropy(rXE_c2))
                e_pur_c2 = max(0.0, 1.0 - abs(dot(psi_c2, psi_t_c2)))
                e_ref_c2 = trace_dist_herm(rA_c2, sigA_c2)
                e_eff_c2 = max(e_ref_c2, e_pur_c2)  # bounds both D_tr and 1 - |<Psi|Psi_tilde>|
                kl_c2 = 0.0
                d_q_qbar_sq = 0.0
                d_qt_q_sq = 0.0
                d_qt_qbar_sq = 0.0
                sum_p_d2 = 0.0
                ds_list = []
                for e_flag, (pw, s_idx) in enumerate(zip(ps_c2, (s_a, s_b))):
                    pi_s = pi_list[s_idx]
                    diff_s = [[pi_s[i][j] - rX_c2[i][j] for j in range(4)] for i in range(4)]
                    ev_d, ec_d = jacobi_hermitian(diff_s)
                    d_s = 0.5 * sum(abs(x) for x in ev_d)
                    ds_list.append(d_s)
                    Q_s = [[0j] * 4 for _ in range(4)]
                    for k_ev, val_ev in enumerate(ev_d):
                        if val_ev > 1e-13:
                            for i in range(4):
                                for j in range(4):
                                    Q_s[i][j] += ec_d[i][k_ev] * ec_d[j][k_ev].conjugate()
                    a_s = sum(Q_s[i][j] * pi_s[j][i] for i in range(4) for j in range(4)).real
                    c_s = sum(Q_s[i][j] * rX_c2[j][i] for i in range(4) for j in range(4)).real
                    assert abs((a_s - c_s) - d_s) < 1e-11
                    pp_s = max(0.0, rE_c2[e_flag][e_flag].real)
                    if pp_s < 1e-14:
                        c2b_pprime_zero += 1
                    cond_X = [[0j] * 4 for _ in range(4)]
                    for a2 in (0, 1):
                        v4 = [psi_c2[x_bits | (a2 << 2) | (e_flag << 3)] for x_bits in range(4)]
                        for i in range(4):
                            for j in range(4):
                                cond_X[i][j] += v4[i] * v4[j].conjugate()
                    q_s0 = max(0.0, sum(Q_s[i][j] * cond_X[j][i] for i in range(4) for j in range(4)).real)
                    q_s1 = max(0.0, pp_s - q_s0)
                    fib_c2 = 0.0
                    for q_v, qb_v, qt_v in (
                        (q_s0, pp_s * max(0.0, c_s), pw * max(0.0, a_s)),
                        (q_s1, pp_s * max(0.0, 1.0 - c_s), pw * max(0.0, 1.0 - a_s)),
                    ):
                        if q_v > 1e-15 and qb_v > 1e-15:
                            kl_c2 += q_v * log(q_v / qb_v)
                        d_q_qbar_sq += (sqrt(q_v) - sqrt(qb_v)) ** 2
                        d_qt_q_sq += (sqrt(qt_v) - sqrt(q_v)) ** 2
                        df = (sqrt(qt_v) - sqrt(qb_v)) ** 2
                        fib_c2 += df
                        d_qt_qbar_sq += df
                    assert fib_c2 >= pw * (d_s ** 2) - 1e-11
                    sum_p_d2 += pw * (d_s ** 2)
                # Explicit step-by-step verification of DPI, root-L2 triangle, Eq. (C3), and double-weighted averaging:
                assert d_q_qbar_sq <= kl_c2 + 1e-11 <= I_c2 + 1e-10
                assert d_qt_q_sq <= 2.0 * e_pur_c2 + 1e-11
                assert sqrt(d_qt_qbar_sq) <= sqrt(d_q_qbar_sq) + sqrt(d_qt_q_sq) + 1e-11
                assert sum_p_d2 <= d_qt_qbar_sq + 1e-11 <= (sqrt(I_c2) + sqrt(2.0 * e_eff_c2)) ** 2 + 1e-10
                d_pair = trace_dist_herm(pi_list[s_a], pi_list[s_b])
                avg_d = sum(pw * d_s for pw, d_s in zip(ps_c2, ds_list))
                dbl_wt = 2.0 * ps_c2[0] * ps_c2[1] * d_pair
                assert avg_d <= e_ref_c2 + dbl_wt + 1e-10 <= e_eff_c2 + 8.0 * sum_p_d2 + 1e-10
                rhs_c2_lin = e_eff_c2 + 8.0 * (sqrt(I_c2) + sqrt(2.0 * e_eff_c2)) ** 2
                rhs_c2_sq = sqrt(I_c2) + sqrt(2.0 * e_eff_c2)
                d_min_c2 = min(ds_list)
                assert d_min_c2 <= min(rhs_c2_sq, rhs_c2_lin) + 1e-10
                ev_rXc2, _ = jacobi_hermitian(rX_c2)
                af_c2 = sum(l ** 3 for l in ev_rXc2) - (sum(l ** 2 for l in ev_rXc2)) ** 2
                assert -1e-13 <= af_c2 <= 7.0 * d_min_c2 + 1e-11
                if d_min_c2 > 1e-6 and rhs_c2_lin < 0.25:
                    c2b_nonvac += 1
    assert c2b_pprime_zero >= 3 and c2b_nonvac >= 15

    # 3d. Corollary 2(b) eps_R = 0 second-moment 2x sharpening Eq. (12c) via Holevo + quantum Pinsker:
    #     verify support inclusion, per-term Pinsker 2*d_s^2 <= D(pi_s || rho_X), classical-block relative
    #     entropy identity, sum_s p_s D(pi_s || rho_X) <= I(X:E), and min_s d_s <= min(sqrt(I_R/2), 4*I_R)
    #     across 21 exact eps_R=0 4-qubit buffer states + E=empty boundary check!
    def qrel_ent_herm(rho_q, sig_q):
        ev_rq, _ = jacobi_hermitian(rho_q)
        ev_sq, ec_sq = jacobi_hermitian(sig_q)
        dq = len(rho_q)
        tr_r = sum(l * log(l) for l in ev_rq if l > 1e-15)
        tr_s = 0.0
        for kq, lsq in enumerate(ev_sq):
            vq = [ec_sq[rq][kq] for rq in range(dq)]
            wt_q = dot(vq, mat_vec(rho_q, vq)).real
            if lsq > 1e-15:
                tr_s += wt_q * log(lsq)
            else:
                assert wt_q <= 1e-12  # strict support check: supp(rho_q) <= supp(sig_q)
        return tr_r - tr_s

    c2c_nonvac = 0
    for s_a, s_b in ((0, 1), (0, 2), (1, 2)):
        for pw0 in (0.0005, 0.001, 0.003, 0.01, 0.05, 0.2, 0.5):
            ps_0 = [pw0, 1.0 - pw0]
            psi_0 = [0j] * 16
            for e_flag, (pw, s_idx) in enumerate(zip(ps_0, (s_a, s_b))):
                for a_bits in range(8):
                    psi_0[a_bits | (e_flag << 3)] += sqrt(pw) * stA3[s_idx][a_bits]
            rX_0 = reduced_dm(psi_0, 4, [0, 1])
            rE_0 = reduced_dm(psi_0, 4, [3])
            rXE_0 = reduced_dm(psi_0, 4, [0, 1, 3])
            I_0 = max(0.0, vn_entropy(rX_0) + vn_entropy(rE_0) - vn_entropy(rXE_0))
            ds_0 = [trace_dist_herm(pi_list[s_idx], rX_0) for s_idx in (s_a, s_b)]
            rel_terms = [qrel_ent_herm(pi_list[s_idx], rX_0) for s_idx in (s_a, s_b)]
            for d_s0, rel_s0 in zip(ds_0, rel_terms):
                assert 2.0 * d_s0 * d_s0 <= rel_s0 + 1e-11  # per-term quantum Pinsker
            holevo_0 = sum(pw * rel_s0 for pw, rel_s0 in zip(ps_0, rel_terms))
            # Verify classical-block identity: sum_s p_s D(pi_s || rho_X) == S(rho_X) - sum_s p_s S(pi_s)
            chi_0 = vn_entropy(rX_0) - sum(pw * vn_entropy(pi_list[s_idx]) for pw, s_idx in zip(ps_0, (s_a, s_b)))
            assert abs(holevo_0 - chi_0) < 1e-11
            sum_pd2_0 = sum(pw * d * d for pw, d in zip(ps_0, ds_0))
            assert holevo_0 <= I_0 + 1e-11
            assert 2.0 * sum_pd2_0 <= holevo_0 + 1e-11
            bnd_0 = min(sqrt(I_0 / 2.0), 4.0 * I_0)
            assert min(ds_0) <= bnd_0 + 1e-11
            if 4.0 * I_0 < sqrt(I_0 / 2.0) < 0.1:
                c2c_nonvac += 1
    assert c2c_nonvac >= 6
    # E = empty boundary check: A = [0,1,2] is the full 3-qubit pure stabilizer state |stA3[2]>, I_R = 0 => d_min = 0
    rX_emptyE = reduced_dm(stA3[2], 3, [0, 1])
    assert trace_dist_herm(rX_emptyE, pi_list[2]) < 1e-14 and abs(qrel_ent_herm(pi_list[2], rX_emptyE)) < 1e-14
    # 4. 1D critical TFIM (n = 8, 10, 12): exact E0, monotone I({0}:B_R({0})^c),
    #    Pinsker correlator bound, W_01 witness, and direct dual local RoM >= 2/(n sin(pi/(2n))) > 4/pi ~ 1.27324
    def tfim_gs(n):
        dim = 1 << n
        diag = [float(sum(-1 if ((s >> i) & 1) == ((s >> ((i + 1) % n)) & 1) else 1 for i in range(n)))
                for s in range(dim)]

        def apply_H(v):
            out = [diag[s] * v[s] for s in range(dim)]
            for i in range(n):
                bit = 1 << i
                for s in range(dim):
                    out[s] -= v[s ^ bit]
            return out

        rng_l = Random(100 + n)
        q0 = [rng_l.gauss(0, 1) for _ in range(dim)]
        nrm = sqrt(dot(q0, q0))
        Q = [[x / nrm for x in q0]]
        alphas, betas = [], []
        prev = [0.0] * dim
        beta = 0.0
        for k in range(80):
            w_vec = apply_H(Q[-1])
            if k > 0:
                w_vec = [wi - beta * pi_ for wi, pi_ in zip(w_vec, prev)]
            alpha = dot(Q[-1], w_vec)
            alphas.append(alpha)
            w_vec = [wi - alpha * qi for wi, qi in zip(w_vec, Q[-1])]
            for qj in Q:
                ov = dot(qj, w_vec)
                w_vec = [wi - ov * qji for wi, qji in zip(w_vec, qj)]
            beta = sqrt(dot(w_vec, w_vec))
            if beta < 1e-13:
                break
            betas.append(beta)
            prev = Q[-1]
            Q.append([wi / beta for wi in w_vec])
        m_dim = len(alphas)
        T = [[0.0] * m_dim for _ in range(m_dim)]
        for i in range(m_dim):
            T[i][i] = alphas[i]
            if i + 1 < m_dim:
                T[i][i + 1] = T[i + 1][i] = betas[i]
        tevals, tevecs = jacobi_symmetric(T)
        E0 = tevals[0]
        psi = [0.0] * dim
        for k in range(m_dim):
            c = tevecs[k][0]
            qk = Q[k]
            for s in range(dim):
                psi[s] += c * qk[s]
        nrm = sqrt(dot(psi, psi))
        psi = [x / nrm for x in psi]
        Hpsi = apply_H(psi)
        res = sqrt(sum((Hpsi[s] - E0 * psi[s]) ** 2 for s in range(dim)))
        assert res < 1e-9
        return E0, psi

    stabs2 = pure_stab_states(2)
    W01 = [[0j] * 4 for _ in range(4)]
    mat_add_scaled(W01, pauli_matrix_complex("ZZ"), 0.5)
    mat_add_scaled(W01, pauli_matrix_complex("XI"), 0.5)
    assert abs(max(dot(s, mat_vec(W01, s)).real for s in stabs2) - 0.5) < 1e-12
    assert abs(max(abs(2.0 * dot(s, mat_vec(W01, s)).real) for s in stabs2) - 1.0) < 1e-12
    D2_asymp_lb = (4.0 - pi) / (2.0 * pi * sqrt(2.0))
    RoM_asymp_direct = 4.0 / pi

    summary_parts = []
    for n in (8, 10, 12):
        E0, psi = tfim_gs(n)
        assert abs(E0 - (-2.0 / sin(pi / (2.0 * n)))) < 1e-9
        rho01 = reduced_dm(psi, n, [0, 1])
        w01_val = sum(W01[r][c] * rho01[c][r] for r in range(4) for c in range(4)).real
        D2_lb = (w01_val - 0.5) / sqrt(2.0)
        RoM_lb = 1.0 + 2.0 * D2_lb
        RoM_direct = 2.0 * w01_val
        assert D2_lb > D2_asymp_lb > 0.0966 and RoM_lb > 1.1932
        assert abs(RoM_direct - 2.0 / (n * sin(pi / (2.0 * n)))) < 1e-9 and RoM_direct > RoM_asymp_direct > 1.2732
        D2_lb_floor = floor(D2_lb * 10000.0) / 10000.0

        S_X = vn_entropy(reduced_dm(psi, n, [0]))
        prev_I = float("inf")
        vals = []
        for R in (1, 2, 3):
            B_R = sorted({i % n for i in range(-R, R + 1)})
            B_R_mX = [q for q in B_R if q != 0]
            S_BR = vn_entropy(reduced_dm(psi, n, B_R))
            S_BR_mX = vn_entropy(reduced_dm(psi, n, B_R_mX))
            I_val = S_X + S_BR - S_BR_mX
            assert 0 <= I_val <= prev_I + 1e-10
            prev_I = I_val
            vals.append(round(I_val, 4))
            for j in range(n):
                if j not in B_R:
                    m0 = sum((-1.0 if s & 1 else 1.0) * psi[s] * psi[s] for s in range(1 << n))
                    mj = sum((-1.0 if (s >> j) & 1 else 1.0) * psi[s] * psi[s] for s in range(1 << n))
                    m0j = sum((-1.0 if ((s & 1) ^ ((s >> j) & 1)) else 1.0) * psi[s] * psi[s] for s in range(1 << n))
                    assert abs(m0j - m0 * mj) <= sqrt(2.0 * I_val) + 1e-10
        summary_parts.append(f"n={n}:I={vals},D2>={D2_lb_floor:.4f}")
    return (
        f"c_*~{c_opt:.5f} sat exact (+curve), 480 purif ({n_lin_nonvac} lin<0.5), Cor2(a) m=3,4 CE & "
        f"Cor2(b) Eqs.(12b)-(12c) |X|-indep DPI ({c2b_nonvac} nonvac, 4*I_R OK); TFIM {', '.join(summary_parts)} (RoM>4/pi~1.2732)"
    )


def proposition3_boundary_and_variance():
    """Group 6: Verify Proposition 3 random-code counting bound (E1) first passing sizes
    (k0=1..6), full [[5,1,3]] distance-3 purity + weight-3 logical IIXYX + explicit T-conjugation,
    and genuine 7-qubit (N=5 designated outputs > 2^h=4, plus 2 discarded ancillas) depth-2 circuit."""
    def passes(m, k0):
        total = sum(3 ** j * comb(m, j) for j in range(1, k0 + 1))
        return total * (2 ** (m + 1) - 1) < 2 ** (2 * m) - 1

    sizes = []
    for k0 in range(1, 7):
        m = k0 + 1
        while not passes(m, k0):
            m += 1
        assert all(not passes(j, k0) for j in range(1, m))
        sizes.append(m)
    assert sizes == [5, 10, 15, 20, 25, 30]

    stabs = [string(s) for s in ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"]]
    assert all(not anti(a, b) for a, b in combinations(stabs, 2))
    stab_labels = {0}
    for s in stabs:
        lbl = label(s, 5)
        stab_labels |= {x ^ lbl for x in stab_labels}
    assert len(stab_labels) == 16
    for q in range(5):
        for c in "XYZ":
            assert any(anti(site(c, q), s) for s in stabs)
    for q1, q2 in combinations(range(5), 2):
        for c1, c2 in product("XYZ", repeat=2):
            assert any(anti(mul(site(c1, q1), site(c2, q2)), s) for s in stabs)
    # Explicit signed normalized generator/logical basis for exact Eq. (14) equality:
    # g1 = XZZXI (anticommutes with Z_0); g2 = IXZZX, g3' = g1*g3 = +IZYYZ, g4 = ZXIXZ and logicals IIXYX, ZZZZZ
    # all commute with Z_0 (and hence with T_0).
    log3 = string("IIXYX")
    logZ = string("ZZZZZ")
    assert all(not anti(log3, s) for s in stabs) and label(log3, 5) not in stab_labels
    assert all(not anti(logZ, s) for s in stabs) and label(logZ, 5) not in stab_labels
    assert anti(log3, logZ)
    g3_prime = mul(stabs[0], stabs[2])
    izyyz = string("IZYYZ")
    assert g3_prime == izyyz  # exact signed tuple equality (phase = +1, not merely label equality!)
    norm_gens = [stabs[0], stabs[1], g3_prime, stabs[3]]
    norm_labels = {0}
    for s in norm_gens:
        lbl = label(s, 5)
        norm_labels |= {x ^ lbl for x in norm_labels}
    assert norm_labels == stab_labels  # generates the exact same [[5,1,3]] stabilizer group
    Z0 = site("Z", 0)
    assert anti(norm_gens[0], Z0) == 1
    assert all(not anti(op, Z0) for op in (norm_gens[1], norm_gens[2], norm_gens[3], log3, logZ))
    # Explicit 32-dim single-block trial-state energy check verifying exact equality <s_0|H_rot|s_0> = (1-1/sqrt(2))/2!
    gen_strs = ("XZZXI", "IXZZX", "IZYYZ", "ZXIXZ")
    # Build pure stabilizer ground state |s_0> = |0_L> (joint +1 eigenstate of all 4 generators and ZZZZZ):
    P_5q = [pauli_matrix_complex(gs) for gs in gen_strs]
    LZ_5q = pauli_matrix_complex("ZZZZZ")
    H_cat5 = [[2.5 if i == j else 0j for j in range(32)] for i in range(32)]
    for Gm in P_5q:
        mat_add_scaled(H_cat5, Gm, -0.5)
    mat_add_scaled(H_cat5, LZ_5q, -0.5)
    ev5, ec5 = jacobi_hermitian(H_cat5)
    assert abs(ev5[0]) < 1e-12 and ev5[1] > 0.99
    s0_5q = [ec5[r][0] for r in range(32)]
    # Apply T_0 = diag(1, exp(i*pi/4)) on site 0 (LSB): H_rot = T_0 H_inner T_0^dagger
    t0_ph = [cmath.exp(1j * pi / 4.0) if (x & 1) else (1.0 + 0j) for x in range(32)]
    H_inner5 = [[2.0 if i == j else 0j for j in range(32)] for i in range(32)]
    for Gm in P_5q:
        mat_add_scaled(H_inner5, Gm, -0.5)
    H_rot5 = [[t0_ph[r] * H_inner5[r][c] * t0_ph[c].conjugate() for c in range(32)] for r in range(32)]
    e_stab_blk = dot(s0_5q, mat_vec(H_rot5, s0_5q)).real
    gs_rot5 = [t0_ph[x] * s0_5q[x] for x in range(32)]
    e_gs_blk = dot(gs_rot5, mat_vec(H_rot5, gs_rot5)).real
    assert abs(e_gs_blk) < 1e-12
    assert abs(e_stab_blk - 0.5 * (1.0 - 1.0 / sqrt(2.0))) < 1e-12
    p, q = string("XZZXI"), string("YZZXI")
    assert anti(p, q) and mul(p, p) == mul(q, q) == I
    assert mul(p, q) == mul(IM, site("Z", 0))
    assert mul(q, p) == mul((3, 0, 0), site("Z", 0))
    # Explicit 1-qubit matrix verification T X T^dagger = (X + Y)/sqrt(2) on site 0
    T1 = [[1.0 + 0j, 0j], [0j, cmath.exp(1j * pi / 4.0)]]
    T1d = [[1.0 + 0j, 0j], [0j, cmath.exp(-1j * pi / 4.0)]]
    X1, Y1 = pauli_matrix_complex("X"), pauli_matrix_complex("Y")
    TXT = mat_mul(mat_mul(T1, X1), T1d)
    for r in range(2):
        for c in range(2):
            assert abs(TXT[r][c] - (X1[r][c] + Y1[r][c]) / sqrt(2.0)) < 1e-13

    # Genuine 7-qubit (N=5 designated outputs > 2^h=4, plus 2 discarded ancillas) depth-2 circuit
    n_tot, N, h = 7, 5, 2
    dim = 1 << n_tot
    single_in = [
        (1.0 / sqrt(2.0), 1.0 / sqrt(2.0)),
        (1.0 / sqrt(2.0), 1.0 / sqrt(2.0)),
        (1.0, 0.0),
        (1.0 / sqrt(2.0), 1.0 / sqrt(2.0)),
        (1.0, 0.0),
        (1.0 / sqrt(2.0), 1.0 / sqrt(2.0)),
        (1.0 / sqrt(2.0), 1.0 / sqrt(2.0)),
    ]
    omega = [1.0] * dim
    for x in range(dim):
        amp = 1.0
        for q_idx in range(n_tot):
            amp *= single_in[q_idx][(x >> q_idx) & 1]
        omega[x] = amp

    layers = [
        [("CNOT", 0, 2), ("CNOT", 1, 5), ("CRY", 3, 6)],
        [("CNOT", 2, 3), ("CNOT", 5, 4), ("CNOT", 1, 6)],
    ]

    def apply_layer(vec, layer, inv=False):
        out = list(vec)
        for kind, a, b in layer:
            nxt = [0.0] * dim
            ca, tb = 1 << a, 1 << b
            if kind == "CNOT":
                for x in range(dim):
                    nxt[x ^ tb if (x & ca) else x] = out[x]
            else:
                ang = -0.7 if inv else 0.7
                c_a, s_a = cos(ang), sin(ang)
                for x in range(dim):
                    if not (x & ca):
                        nxt[x] += out[x]
                    elif not (x & tb):
                        v0, v1 = out[x], out[x | tb]
                        nxt[x] += c_a * v0 - s_a * v1
                        nxt[x | tb] += s_a * v0 + c_a * v1
            out = nxt
        return out

    def apply_U(vec):
        v = vec
        for layer in layers:
            v = apply_layer(v, layer, inv=False)
        return v

    def apply_Udag(vec):
        v = vec
        for layer in reversed(layers):
            v = apply_layer(v, layer, inv=True)
        return v

    s_list = []
    for i in range(n_tot):
        cone = {i}
        for layer in layers:
            new_cone = set(cone)
            for _, a, b in layer:
                if a in cone or b in cone:
                    new_cone.add(a)
                    new_cone.add(b)
            cone = new_cone
        s_list.append(len(cone & set(range(N))))
    # Since N=5 > 2^h=4, checking max(s_list) <= 2^h < N is genuinely non-trivial!
    assert sum(s_list) <= N * (2 ** h) and max(s_list) <= (2 ** h) < N

    f_vals = [float(popcount(x & ((1 << N) - 1))) for x in range(dim)]
    U_om = apply_U(omega)
    mean_f = sum(f_vals[x] * U_om[x] * U_om[x] for x in range(dim))
    var_f = sum((f_vals[x] - mean_f) ** 2 * U_om[x] * U_om[x] for x in range(dim))
    F_om = apply_Udag([f_vals[x] * U_om[x] for x in range(dim)])
    sum_site = 0.0
    for i in range(n_tot):
        a0, a1 = single_in[i]
        bit = 1 << i
        norm2 = 0.0
        for x in range(dim):
            if (x & bit) == 0:
                v0, v1 = F_om[x], F_om[x | bit]
                proj = a0 * v0 + a1 * v1
                norm2 += (v0 - a0 * proj) ** 2 + (v1 - a1 * proj) ** 2
        assert norm2 <= s_list[i] ** 2 + 1e-12
        sum_site += norm2
    sum_s2 = sum(s * s for s in s_list)
    bound_2h = N * (2 ** (2 * h))
    assert var_f <= sum_site + 1e-12
    assert sum_site <= sum_s2 + 1e-12
    assert sum_s2 <= bound_2h
    return (
        f"E1 sizes {sizes}, [[5,1,3]] full d=3 + 3/4-gen & logicals T_0-commuting (exact Eq.14) & T-conj, "
        f"7q(N=5) depth-2 Var={var_f:.3f}<=sum_i={sum_site:.3f}<=sum_s2={sum_s2}<=N*2^(2h)={bound_2h}"
    )


def summary():
    groups = (
        commuting_radius2_and_stability,
        hjw_and_twirl,
        approx_rigidity_band_and_twirl,
        solvable_perturbed_toric_code,
        gapless_mi_and_flat_spectrum,
        proposition3_boundary_and_variance,
    )
    assert len(groups) == len(set(groups)) == 6
    for group in groups:
        result = group()
        print("PASS  %-38s %s" % (group.__name__, result), flush=True)
    print("All 6 Paper B2 verification groups passed.")


if __name__ == "__main__":
    summary()
