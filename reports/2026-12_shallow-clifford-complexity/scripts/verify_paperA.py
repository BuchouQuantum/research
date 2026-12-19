"""Paper A verification suite. Run python3 -I -B -S scripts/verify_paperA.py with assertions enabled.

Certificates use integers, fractions, fixed-point intervals and Z[sqrt(7)].
Numerical tests use binary64 and reproducible pseudo-random data.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, cos, factorial, isqrt, log, log2, pi, prod, sin, sqrt
from cmath import exp

if not __debug__:
    raise RuntimeError("Assertions must be enabled. Remove -O.")


def popcount(x):
    return bin(x).count("1")


def dot(x, y):
    return popcount(x & y) & 1


def sign(bit):
    return 1 - 2*(bit & 1)


def linear(rows, x):
    return sum(dot(row, x) << i for i, row in enumerate(rows))


def span(basis):
    result = {0}
    for x in basis:
        result |= {s ^ x for s in result}
    return result


def samples(seed):
    """Park-Miller generator on (0,1), independent stream per experiment."""
    while True:
        seed = 16807*seed % 2147483647
        yield seed/2147483647


# Closed intervals [l,h]/S. No floating point conversion in certificates.
S = 10**45


def ceildiv(a, b):
    return -(-a // b)


class I:
    __slots__ = ("l", "h")

    def __init__(self, l, h):
        assert l <= h
        self.l, self.h = l, h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, b):
        b = box(b)
        return I(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-box(b))

    def __rsub__(self, b):
        return box(b) + (-self)

    def __mul__(self, b):
        b = box(b)
        v = (self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h)
        return I(min(v)//S, ceildiv(max(v), S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = box(b)
        assert b.l > 0
        return self * I(S*S//b.h, ceildiv(S*S, b.l))

    def __rtruediv__(self, b):
        return box(b)/self

    def inside(self, low, high):
        assert F(low)*S < self.l <= self.h < F(high)*S, (self.l, self.h)

    def prefix(self, digits):
        self.inside(digits, F(digits)+F(1, 10**len(digits.split(".")[1])))


def box(x):
    if isinstance(x, I):
        return x
    assert isinstance(x, (int, str, F))
    y = F(x)*S
    return I(y//1, -(-y//1))


def root(x):
    x = box(x)
    assert x.l >= 0
    return I(isqrt(x.l*S), isqrt(x.h*S)+1)


# 2 atanh(z) through z^169 and exp(y) through y^100. One extra unit
# bounds the tails for 0 <= z <= 1/3, 0 <= y <= 1.
assert 2*S*9 < 171*8*3**171 and 3*S < factorial(101)


def ln_reduced(a, b):
    assert b <= a <= 2*b
    l, h = (a-b)*S//(a+b), ceildiv((a-b)*S, a+b)
    ll, hh = l*l//S, ceildiv(h*h, S)
    lo = hi = 0
    for j in range(169, 0, -2):
        lo = S//j + lo*ll//S
        hi = ceildiv(S, j) + ceildiv(hi*hh, S)
    return I(2*l*lo//S, ceildiv(2*h*hi, S)+1)


LN2 = ln_reduced(2, 1)


def lg_point(a):
    assert a > 0
    k = a.bit_length()-S.bit_length()
    if (a << max(-k, 0)) < (S << max(k, 0)):
        k -= 1
    return k + ln_reduced(a << max(-k, 0), S << max(k, 0))/LN2


def lg(x):
    x = box(x)
    lo = lg_point(x.l)
    return lo if x.l == x.h else I(lo.l, lg_point(x.h).h)


def pow2_point(a):
    k, r = divmod(a, S)
    y = I(r, r)*LN2
    assert 0 <= y.l <= y.h <= S
    lo = hi = S
    for j in range(100, 0, -1):
        lo = S + lo*y.l//(S*j)
        hi = S + ceildiv(hi*y.h, S*j)
    p, q = 1 << max(k, 0), 1 << max(-k, 0)
    return I(lo*p//q, ceildiv((hi+1)*p, q))


def pow2(x):
    x = box(x)
    lo = pow2_point(x.l)
    return lo if x.l == x.h else I(lo.l, pow2_point(x.h).h)


def probabilities(p, z):
    P = (1+3*(1-4*p/3)**6)/4
    C = (1-p)**6+3*(p/3)**6
    return P, C+z*(P-C)


def inner_code():
    # Explicit dual action for all invertible substitutions.
    tally = [Counter() for e in range(8)]
    for rows in product(range(8), repeat=3):
        perm = [linear(rows, x) for x in range(8)]
        if len(set(perm)) < 8:
            continue
        # XOR of truth table entries is the cubic ANF coefficient.
        phase = [(x == 7) ^ (perm[x] == 7) for x in range(8)]
        assert sum(phase) % 2 == 0
        for e in range(8):
            f = sum(dot(e, perm.index(1 << i)) << i for i in range(3))
            assert all(dot(f, perm[x]) == dot(e, x) for x in range(8))
            tally[e][f] += 1
    assert tally[0] == {0: 168}
    assert all(t == {i: 24 for i in range(1, 8)} for t in tally[1:])
    assert Counter(e >> 1 for e in range(1, 8)) == {0: 1, 1: 2, 2: 2, 3: 2}
    for e, f in product(range(8), repeat=2):
        assert sum(sign(dot(a, e ^ f)) for a in range(8)) == 8*(e == f)

    V = {v for v in range(64) if not dot(v, 63)}
    assert {v for v in V if not any(dot(v, w) for w in V)} == {0, 63}
    p = [16 | (1 << i) for i in range(4)]
    q = [x ^ 15 for x in p]
    assert len(V) == 32 and span(p+[63]) == span(q+[63]) == V
    assert all(dot(x, y) == (i == j) for i, x in enumerate(p) for j, y in enumerate(q))
    for b, c in product(V, repeat=2):
        assert dot(b, c) == dot(linear(q, b), linear(p, c))

    tables = []
    for raw in (False, True):
        table = [[0]*3 for _ in range(7)]
        # Bit planes a,b,c encode all six independent error labels.
        for b, c in product(range(64), repeat=2):
            failed = dot(b, 63) or dot(c, 63)
            logical = linear(p, b) | linear(q, c)
            if not failed:
                assert (logical == 0) == (b in (0, 63) and c in (0, 63))
            col = 0 if failed else 2 if logical else 1
            for a in range(64 if raw else 1):
                table[popcount(a | b | c)][col] += 1
        k = 7 if raw else 3
        assert [sum(row) for row in table] == [comb(6,j)*k**j for j in range(7)]
        # Seven rational evaluations identify every coefficient (degree <= 6).
        for i in range(7):
            t = F(i, 6)
            masses = [sum(row[h]*(t/k)**j*(1-t)**(6-j)
                          for j, row in enumerate(table)) for h in range(3)]
            P, C = probabilities(t*F(6, 7) if raw else t, 0)
            assert masses == [1-P, C, P-C]
        tables.append(table)
    assert tables[0] == [[0,1,0], [18,0,0], [90,0,45], [420,0,120],
                         [900,0,315], [1098,0,360], [546,3,180]]
    assert tables[1][1] == [36,6,0]
    for x, y, c in product(range(2), repeat=3):
        assert c-(x^c)-(y^c)+(x^y^c) == 4*x*y*c-2*x*y
        for a, b in product(range(2), repeat=2):
            parity = x ^ y
            first = x ^ (c & parity) ^ a
            u, v = (y, x) if c else (x, y)
            assert (first, first ^ parity) == (u ^ a, v ^ a)
            assert sign(b*parity) == sign(b*u)*sign(b*v)


def certify_rates(R, A, B, D):
    # Above 1/16 use z=1. Below it Q''=P''+(z-1)(P''-C'') > 0.
    cut = F(1,16)
    assert max(abs(1-4*t/3) for t in (cut, F(1))) == F(11,12)
    tail = pow2(1-R)-2*probabilities(cut, 1)[0]
    tail.prefix(".206186331956196917")
    assert (1-4*cut/3)/(1-cut) == F(44,45)
    assert (40*F(44,45)**4-30)*(1-cut)**4-30*cut**4/243 > F("5.06838")

    def split(a, b, depth):
        m = (a+b)/2
        z = F(".0177165")/m**2
        assert z > 1
        u = lg(z)
        t = u/(B+u)
        f = 1-t
        assert 0 < f.l <= f.h < S
        V, H = probabilities(m, z)
        v, h = pow2(f*lg(V)), pow2(-t*A+f*lg(H))
        rhs = pow2(1-R-t*D)

        def gap(p):
            P, Q = probabilities(p, z)
            # Concave powers lie below tangents. The tangent bound is
            # convex in p, so its maximum occurs at an interval endpoint.
            return (rhs-v*(t+f*P/V)-h*(t+f*Q/H)).l

        margin, endpoint = min((gap(p), p) for p in (a,b))
        if margin > S//10**9:
            return [(margin, a, b, endpoint, depth)]
        assert depth < 20
        return split(a,m,depth+1)+split(m,b,depth+1)

    cells = split(F(0), cut, 0)
    assert len(cells) == 28 and max(c[4] for c in cells) == 13
    assert cells[0][1] == 0 and cells[-1][2] == cut
    assert all(c[2] == d[1] for c, d in zip(cells, cells[1:]))
    margin, a, b, endpoint, depth = min(cells)
    assert (a,b,endpoint,depth) == (F(1311,131072), F(41,4096), F(41,4096), 13)
    assert F("8.5e-9") < F("8.5246056021379e-9") < F(margin,S) < F("8.524605602138e-9")
    print("    28 cells, depth 13, min gap %.12g at %s" % (margin/S, endpoint))


def witness_6to4():
    inner_code()
    s,v,w,x,y,p0 = map(box, (".52601136", ".48524928", ".69135610",
                             ".62902068", ".25117795", ".993319862756"))
    R,A,B,D = map(box, (".32542670", "1.46846514", "4.49845585", ".123670483"))
    cs, cv, cw = (root(1-z*z) for z in (s,v,w))
    sv, sw = s*v+cs*cv, s*w+cs*cw
    W, U = 2*(w+cw), 2*(x+y)
    r0, d0 = root(x*x+y*y), root((w-x)*(w-x)+(cw-y)*(cw-y))
    G = 16*(r0-y)/U
    A0 = (16*(1-r0-d0)-U*lg(1-p0+p0*pow2(-G)))/W
    B0, D0 = -U*lg(1-p0)/W, 16*(1-sw)/W
    # Half perimeter, in circular order A_s, A_v, B_s, -A_s, -A_v, -B_s.
    assert 0 < v.l < s.l < S
    W0 = root(2-2*sv)+root(2+2*s*v-2*cs*cv)+2*cs
    e = (R*(1-v)-8*(1-sv))/(6*(1+v))
    assert U.l == U.h == F("1.76039726")*S and U.h < W.l
    for value, prefix in ((W,"2.82774056372548756971"), (r0,".67731630604457242758"),
                          (d0,".47544037276313269512"), (G,"3.87311083221815446435"),
                          (A0,"1.46846514015751617522"), (B0,"4.49845584832334766751"),
                          (D0,".12367048123041487859"), (W0,"2.75974927596704446978"),
                          (e,".01779532051895240496"), (e/4,".00444883012973810124")):
        value.prefix(prefix)
    assert (A0-A).l > F("1.5751617522e-10")*S
    assert (B-B0).l > F("1.6766523324e-9")*S
    assert (D-D0).l > F("1.7695851214e-9")*S
    target = F(".01779532")
    assert e.l > target*S and (e/4).l > F(".00444883")*S
    eps = eta = box("1e-10")
    rank = eps*((1+v)*6*target-(1-v)*R)+8*(eps+root(1-2*eps*sv+eps*eps)-1)
    deletion = 16*(eta+root(1-2*eta*sw+eta*eta)-1)-eta*W*D
    rank.inside("-4.624e-19","-4.623e-19")
    deletion.inside("-4.970e-19","-4.969e-19")
    certify_rates(R,A,B,D)
    print("    GL=168, data=4096, raw=262144, e_CCZ=%.16f, e_T=%.16f" % (e.l/S,e.l/(4*S)))


def old_witness_cap():
    cap, coeff = F(".011"), F(".54")
    assert F(1,91) < cap and F(27,10)*F(LN2.l,S)*coeff > 1
    assert sum(F(1,factorial(i)) for i in range(6)) > F(27,10)
    checks = []
    for i in range(50):
        x = box(F(i+1,50))
        y = root(1-x*x)
        for k in range(1,91):
            H = cap*k*(50+i)/(50-i)
            if H >= 1:
                continue
            q = H/(coeff+H)
            assert coeff*q/(1-q) == H
            G = 2*k*(1-y)/(x+y)
            g = 1-pow2(-G)
            if g.h <= q*S:
                continue
            assert q*S < g.l and g.h < S
            rel = q*lg(q/g)+(1-q)*lg((1-q)/(1-g))
            ratio = rel/(2*H)
            assert ratio.h < S
            checks.append((ratio,k,i))
    assert len(checks) == 1088
    best,k,i = max(checks, key=lambda item: item[0].l)
    assert (k,i) == (4,32) and all(v.h < best.l for v,_,_ in checks if v is not best)
    best.prefix(".92344450682340887921")
    print("    1088 cells, max D/(2H)=%.15f at (4,32)" % (best.l/S))


def pauli(label, vec):
    """Hermitian representative indexed by x + d*z."""
    d = len(vec)
    x,z = label % d, label // d
    phase = 1j**(popcount(x&z) % 4)
    return [phase*(-1)**popcount((j^x)&z)*vec[j^x] for j in range(d)]


def numerator(v, label):
    z = sum(x.conjugate()*y for x,y in zip(v,pauli(label,v)))
    assert z.imag == 0 and z.real == int(z.real)
    return int(z.real)


def magic(v):
    d = len(v)
    norm = numerator(v,0)
    return 1-F(sum(numerator(v,k)**4 for k in range(d*d)), d*norm**4)


def all_affine_subspaces(n):
    """Yield (dim, anchor, basis_tuple, elements_tuple) for every nonempty affine subspace of F_2^n."""
    for k in range(n + 1):
        for pivs in combinations(range(n), k):
            non_pivs = [j for j in range(n) if j not in pivs]
            free_cols_per_row = [[j for j in non_pivs if j > pivs[r]] for r in range(k)]
            total_free = sum(len(fc) for fc in free_cols_per_row)
            for mask in range(1 << total_free):
                basis = []
                bit_pos = 0
                for r in range(k):
                    row = 1 << pivs[r]
                    for j in free_cols_per_row[r]:
                        if (mask >> bit_pos) & 1:
                            row |= 1 << j
                        bit_pos += 1
                    basis.append(row)
                elems_lin = [0]
                for b in basis:
                    elems_lin += [x ^ b for x in elems_lin]
                for coset_mask in range(1 << len(non_pivs)):
                    anchor = 0
                    for idx, j in enumerate(non_pivs):
                        if (coset_mask >> idx) & 1:
                            anchor |= 1 << j
                    yield k, anchor, tuple(basis), tuple(anchor ^ x for x in elems_lin)


def all_stabilizer_states(n):
    """Return all unnormalized n-qubit pure stabilizer rays (exact affine + quadratic/linear phases)."""
    d = 1 << n
    ph_tbl = (1, 1j, -1, -1j)
    states = []
    for k, anchor, basis, elems in all_affine_subspaces(n):
        pairs = [(a, b) for a in range(k) for b in range(a + 1, k)]
        num_q = len(pairs)
        for qmask in range(1 << num_q):
            q_phase = [0] * (1 << k)
            for u in range(1 << k):
                p = 0
                for idx, (a, b) in enumerate(pairs):
                    if ((qmask >> idx) & 1) and ((u >> a) & 1) and ((u >> b) & 1):
                        p ^= 1
                q_phase[u] = p
            for lvec in product(range(4), repeat=k):
                vec = [0] * d
                for u, x in enumerate(elems):
                    ph = (2 * q_phase[u] + sum(lvec[a] * ((u >> a) & 1) for a in range(k))) & 3
                    vec[x] = ph_tbl[ph]
                states.append(vec)
    return states


def moments():
    # All Gaussian components here and in pauli() are small integers,
    # exactly representable even before conversion to integer moments.
    for d in (2,4,8,16):
        v = [complex((3*i*i+5*i+2)%11-5, (7*i+3)%9-4) for i in range(d)]
        for fixed, state in enumerate((v, v[:d//2]+[0]*(d//2))):
            mass, initial = numerator(state,0), magic(state)
            sums = {4:F(0), 5:F(0)}
            zero = set()
            for g in range(1,d*d):
                image = pauli(g,state)
                total = F(0)
                for s in (-1,1):
                    post = [x+s*y for x,y in zip(state,image)]
                    W = F(numerator(post,0),2*mass)
                    total += W
                    if not W:
                        assert not any(post)
                        zero.add((g,s))
                        continue
                    M = magic(post)
                    for j in sums:
                        sums[j] += W**j*M
                assert total == 2
            if fixed:
                assert (d*d//2,-1) in zero  # Z on the high bit
            for j in sums:
                assert sums[j]/(2*(d*d-1)) == F((d+2**(j-2))*(d-2),d*d-1)*initial
    a4 = a5 = F(1)
    for k in range(1,40):
        d = 2**k
        if k > 1:
            a4 *= F((d+4)*(d-2),d*d-1)
            a5 *= F((d+8)*(d-2),d*d-1)
        assert a4 == F(3,2)/((1+F(2,d))*(1-F(1,d*d)))
        assert a5/a4 == 3/(1+F(4,d))
        assert a4**4/a5**3 >= F(1,18)
    # Appendix B.5 unconditional single-stabilizer 4th-moment overlap bound:
    # F(s, phi)^4 <= 1 - M(phi) = 2^{-M_2(phi)} <= exp(-M(phi)), and multiplicativity of 1 - M.
    stab1 = all_stabilizer_states(1)
    stab2 = all_stabilizer_states(2)
    assert len(stab1) == 6 and len(stab2) == 60
    # Certify all 60 two-qubit stabilizer rays are genuine stabilizers and pairwise non-collinear.
    for i, st in enumerate(stab2):
        assert magic(st) == 0
        ni = numerator(st, 0)
        for j in range(i + 1, len(stab2)):
            nj = numerator(stab2[j], 0)
            ov = sum(a.conjugate()*b for a, b in zip(st, stab2[j]))
            assert abs(ov)**2 < ni*nj - 1e-9
    v1 = [complex(3,-1), complex(2,5)]
    v2 = [complex(1,4), complex(-3,2)]
    vprod = [a*b for a in v1 for b in v2]
    vent = [complex(2,1), complex(-1,3), complex(4,-2), complex(1,1)]
    m1, m2, mp, me = magic(v1), magic(v2), magic(vprod), magic(vent)
    assert 1 - mp == (1 - m1)*(1 - m2)
    # Check both M = 0 (stabilizer equality) and M > 0 (strict outward-rounded .h < .l).
    for vec, stabs, mval in (
        (stab1[0], stab1, F(0)),
        (stab2[0], stab2, F(0)),
        (v1, stab1, m1),
        (vprod, stab2, mp),
        (vent, stab2, me),
    ):
        assert magic(vec) == mval
        nvec = numerator(vec, 0)
        if mval == 0:
            assert 1 - mval == 1
        else:
            assert box(1 - mval).h < pow2(-box(mval)/LN2).l
        for st in stabs:
            nst = numerator(st, 0)
            ov = sum(a.conjugate()*b for a, b in zip(st, vec))
            ov2 = int(round((ov*ov.conjugate()).real))
            assert abs(ov*ov.conjugate() - ov2) == 0
            fid = F(ov2, nst*nvec)
            assert fid**4 <= 1 - mval
    print("    moments: 1..4q signed 4th/5th-moment + 1..39q products + all 6/60 STAB_1/STAB_2 App. B.5 M_2 bound PASS")


def grid():
    N = 2000
    checked = failed = 0
    for i in range(N+1):
        for j in range(i+1):
            R = N*N - (i+1)**2 - (j+1)**2
            if 25*(N*N-R) < 2*N*N or 2*i*i+j*j > N*N:
                continue
            X = max(i, isqrt(max(R,0)))
            A = 125*(X+i) >= 162*N
            B = 125*(X*X+i*j+(i+j)*N) >= 162*(N*N+(i+1)*(j+1))
            C = 125*(X*X-(i+1)**2+2*X*i) >= 162*(N*N+(j+1)**2)
            checked += 1
            failed += int(not (A or B or C))
    assert (checked,failed) == (746134,0)
    assert 162**2*1000**2 > 125**2*2*916**2
    assert F(4)*F(".92") > F("3.4")*F("1.04")**2
    assert F(".92")*F("2.96")/2-F("1.04") == F(".3216")
    # Appendix B.2 pure analytic 5-rectangle certificate (Lemma 4) via outward intervals:
    def f1_iv(s, u):
        t = box(1)/(1+u*u)
        return root(1-s) + root(s*t)
    def g2_iv(s, u):
        d = 1+u*u
        return root(s)*(1+u)/root(d) - s*(1 + F("0.296")*u/d)
    def g3_iv(s, u):
        t = box(1)/(1+u*u)
        return 2*root(s*(1-s)*t) - s*(box("2.296") - F("0.296")*t)
    thr1, thr2 = F("1.296")*S, F("0.296")*S
    assert g2_iv(box(F(2,25)), box(F(3,5))).l > thr2
    assert g2_iv(box(F(2,3)), box(F(3,5))).l > thr2
    assert g2_iv(box(F(1,9)), box(F(2,5))).l > thr2
    assert g2_iv(box(F(2,3)), box(F(2,5))).l > thr2
    assert g3_iv(box(F(2,25)), box(F(3,5))).l > thr2
    assert g3_iv(box(F(1,9)), box(F(3,5))).l > thr2
    assert g3_iv(box(F(2,25)), box(F(2,5))).l > thr2
    assert g3_iv(box(F(11,50)), box(F(2,5))).l > thr2
    assert f1_iv(box(F(11,50)), box(F(2,5))).l > thr1
    assert f1_iv(box(F(29,54)), box(F(2,5))).l > thr1
    print("    integer cells", checked, "failures", failed, "+ 10/10 analytic rectangle endpoints PASS")


def distill():
    hist = Counter()
    for mask in range(1<<15):
        syndrome = 0
        for v in range(1,16):
            if mask & (1<<(v-1)):
                syndrome ^= v
        if syndrome == 0:
            hist[popcount(mask)] += 1
    assert sum(hist.values()) == 2048
    for initial, accept, error in ((".042",".527",".003"),(".003",".955",".000001")):
        p = F(initial)
        z = 1-2*p
        A = (1+15*z**8)/16
        B = (1-(z**15+15*z**7)/(1+15*z**8))/2
        weights = {j:m*p**j*(1-p)**(15-j) for j,m in hist.items()}
        assert sum(weights.values()) == A > F(accept)
        assert sum(w for j,w in weights.items() if j%2)/A == B < F(error)
    # Exact acceptance and signed-error polynomials of degree at most 15.
    for j in range(16):
        p = F(j,15)
        z = 1-2*p
        terms = {i:n*p**i*(1-p)**(15-i) for i,n in hist.items()}
        assert 16*sum(terms.values()) == 1+15*z**8
        assert 16*sum(sign(i)*w for i,w in terms.items()) == z**15+15*z**7
    a, c = F(1,2), F(1,2**23)
    bT = a*F(".00444883")
    assert bT == F(".002224415")
    loss = 1-(1+24*pow2(-bT))*(1+24*F(".000001"))/25
    loss.prefix(".00145506808902")
    cstar = F(3,4)*F(".527")*F(".955")*loss/(18*225*LN2)
    assert F(cstar.l,S) > F("1.95e-7") > c
    print("    32768 errors, a=1/2, c*=%.12g > 2^-23" % (cstar.l/S))


def rank_extent():
    # Appendix H.2 dynamic-threshold recurrence with threshold 1/(2t) and
    # s(t) = max(2, ceil(sqrt(t/(2*ell_t)))) giving constant 2*sqrt(2):
    #   L(t)^2 <= (2t)^{4s-6} + 2*L((t-s)_+)^2 <= 2^{2*sqrt(2*t*log2(2*t))}.
    # Certify BOTH the inductive step 2^{(4s-6)*ell_t - f(t)} + 2^{1 + f(t-s) - f(t)} < 1
    # AND the exact integer recurrence B(t) <= 2^{f(t)} by outward intervals for 1 <= t <= 10000.
    B_rec = [0] * 10001
    B_rec[1] = 1
    f_lo = [0] * 10001
    f_hi = [0] * 10001
    for t in range(1, 10001):
        base = 2 * t
        ell = box(base.bit_length() - 1) if popcount(base) == 1 else lg(base)
        assert S <= ell.l <= ell.h <= t * S
        ft = 2 * root(2 * t * ell)
        f_lo[t], f_hi[t] = ft.l, ft.h
        if t == 1:
            assert B_rec[1] * S <= pow2(I(ft.l, ft.l)).l
            continue
        s = max(2, isqrt(t * S // (2 * ell.l)))
        while 2 * s * s * ell.l < t * S:
            s += 1
        assert 2 <= s <= t
        assert s == 2 or 2 * (s - 1) ** 2 * ell.h < t * S
        assert s == 2 or 2 * s * s * ell.l >= t * S
        assert 2 * (s - 1) - 2 == 2 * s - 4 and 2 * (2 * s - 2) - 2 == 4 * s - 6
        assert 2 * s - 3 <= 4 * s - 6
        # Inductive step: upper bound on 2^{(4s-6)*ell - f(t)} + 2^{1 + f(t-s) - f(t)}.
        diff1_hi = ((4 * s - 6) * ell - ft).h
        p1 = pow2(I(diff1_hi, diff1_hi)).h
        if t == s:
            p2 = 0
        else:
            diff2_hi = S + f_hi[t - s] - ft.l
            p2 = pow2(I(diff2_hi, diff2_hi)).h
        assert p1 + p2 < S, (t, s, p1, p2)
        # Exact integer recurrence majorant:
        B_rec[t] = base ** (4 * s - 6) + 2 * B_rec[t - s]
        assert B_rec[t] * S <= pow2(I(ft.l, ft.l)).l
    print("    rank_extent constant 2*sqrt(2) verified (inductive step + exact recurrence) for 1 <= t <= 10000")


def w_counterexample():
    # xi_b = the b-th coordinate vector simultaneously tests a basis of
    # coefficient functions. Clear the normalization 1/2^j on both sides.
    for j in range(1,6):
        n = 1 << j
        H = [[sign(dot(k,u)) for k in range(n)] for u in range(n)]
        for u,v in product(range(n), repeat=2):
            weights = [a*b for a,b in zip(H[u],H[v])]
            tensor = [sum(a*b for a,b in zip(weights,row)) for row in H]
            assert tensor == [n*int(b == u^v) for b in range(n)]
    cost = 4*root(".45")+1
    assert cost.h < F("3.684")*S and ((4-cost)/box("2.8")).l > S//10
    R = F(".002")
    gain = -lg((1+pow2("-.1"))/2)-F(".01")
    entropy = 2-F(3,4)*lg(3)
    assert gain.l > F(".03913")*S > 4*R*S
    assert (R+entropy).h < S and R < F(".01")/4
    for n in range(1,33):
        for j in range(n+1):
            assert comb(n//2,j)*2**j <= comb(n,j)
    M = 180000
    d = 4**M
    p = F(1,100*d)
    dp = d*p
    assert 1-dp == F(".99") and dp*(1-dp) == F(".0099")
    # Distinct p_i = p*(1+i/(10000*d)), i=1..d. Bernoulli's
    # inequality bounds every product excluding a single site.
    upper = dp*F(10001,10000)
    assert 1-upper > F(".989")
    assert dp*(1-upper) > F(".0098") > F(".009")
    assert dp*(1-upper)/upper > F(".989")
    exponent = R*M/18
    assert exponent == F(M,9000) == 20
    rate = (exponent*F(".9")-1)*F(".009")
    assert rate == F(".153")
    assert pow2(-rate).h < F(".90")*S
    assert pow2(-rate/2).h < F(".95")*S < F(".989")*S
    # Appendix E.7 matching weak-rotation scaling: (1-1/d)^(d-1) > 1/e for d=4^M >= 4.
    for M in range(1, 9):
        d_blk = 4**M
        assert (1 - 1/d_blk)**(d_blk - 1) > exp(-1).real > 4/11
    # Appendix E.7 exact Pauli 4th-moment identity for W_d (d = 2..8):
    # 1 - M(W_d) = 2^{-d} sum_P <W_d|P|W_d>^4 = (3/d^2 - 2/d^3) + (4/d^2 - 4/d^3) = 7/d^2 - 6/d^3.
    for dw in range(2, 9):
        basis = [1 << j for j in range(dw)]
        bset = set(basis)
        sec_z = sec_w2 = sec_other = 0
        for x in range(1 << dw):
            wx = popcount(x)
            pairs = [(j, (1 << j) ^ x) for j in range(dw) if ((1 << j) ^ x) in bset]
            for z in range(1 << dw):
                if not pairs:
                    continue
                val = sum(sign((z >> j) & 1) for j, _ in pairs)
                # For hermitian i^{|x&z|} X^x Z^z, verify expectation is purely real when nonzero.
                if val:
                    assert (popcount(x & z) & 1) == 0
                v4 = val**4
                if wx == 0:
                    sec_z += v4
                elif wx == 2:
                    sec_w2 += v4
                else:
                    sec_other += v4
        denom = (1 << dw) * (dw**4)
        assert F(sec_z, denom) == F(3*dw - 2, dw**3)
        assert F(sec_w2, denom) == F(4*dw - 4, dw**3)
        assert sec_other == 0
        total_m = F(sec_z + sec_w2, denom)
        assert total_m == F(7*dw - 6, dw**3) < F(7, dw**2)
        if dw == 2:
            assert total_m == 1  # W_2 is a Bell (stabilizer) state
    # Appendix E.7 exact affine-subspace stabilizer fidelity max_{s in STAB} F(s, W_d^{\otimes h}) = (9/(4d))^h (d >= 3):
    # Exhaustively check ALL nonempty affine subspaces of F_2^3 (51), F_2^4 (307),
    # and (F_2^3)^2 = F_2^6 (26,387, including all non-product entangled stabilizer supports).
    for d_w, h_w, expected_aff in ((3, 1, 51), (4, 1, 307), (3, 2, 26387)):
        E_d = {1 << i for i in range(d_w)}
        mask_d = (1 << d_w) - 1
        aff_cnt = 0
        best_ratio = F(0)
        for k_dim, anchor, basis, elems in all_affine_subspaces(d_w * h_w):
            aff_cnt += 1
            hits = 0
            for x in elems:
                y = x
                ok = True
                for _ in range(h_w):
                    if (y & mask_d) not in E_d:
                        ok = False
                        break
                    y >>= d_w
                if ok:
                    hits += 1
            ratio = F(hits * hits, (1 << k_dim) * (d_w ** h_w))
            if ratio > best_ratio:
                best_ratio = ratio
        assert aff_cnt == expected_aff and best_ratio == F(9, 4 * d_w) ** h_w
    # Verify explicit stabilizer state |s_*> = (|100>+|010>+|001>+|111>)/2 x |0^{d-3}> attains 9/(4d) for d=3..6
    # and |s_*>^{\otimes 2} attains (9/12)^2 = 9/16 for d=3, h=2.
    for d_w in range(3, 7):
        s_star = [0] * (1 << d_w)
        for bits in (1, 2, 4, 7):
            s_star[bits] = 1
        assert magic(s_star) == 0
        w_vec = [0] * (1 << d_w)
        for i in range(d_w):
            w_vec[1 << i] = 1
        ov = sum(a * b for a, b in zip(s_star, w_vec))
        assert F(ov * ov, numerator(s_star, 0) * numerator(w_vec, 0)) == F(9, 4 * d_w)
    s3 = [1 if b in (1, 2, 4, 7) else 0 for b in range(8)]
    w3 = [1 if b in (1, 2, 4) else 0 for b in range(8)]
    s3_2 = [a * b for a in s3 for b in s3]
    w3_2 = [a * b for a in w3 for b in w3]
    assert magic(s3_2) == 0
    ov32 = sum(a * b for a, b in zip(s3_2, w3_2))
    assert F(ov32 * ov32, numerator(s3_2, 0) * numerator(w3_2, 0)) == F(9, 16)
    # Outward-interval verification of unconditional Appendix E.7 onset M >= 2 (d = 4^M >= 16, p <= 1/16):
    # q = dp(1-p)^{d-1} > (1/4)(1-1/(4d))^{d-1} > (1/4)e^{-1/4} > 3/16 > 1/6 > q_0 = 9/4^{M+1} for all M >= 2.
    e_iv = pow2(box(1) / LN2)
    assert (45 * e_iv).h < 128 * S
    e_m14 = pow2(-box(F(1, 4)) / LN2)
    assert (F(1, 4) * e_m14).l > F(3, 16) * S

    def d2_iv(x, y):
        return x * lg(x / y) + (1 - x) * lg((1 - x) / (1 - y))

    def h2_iv(x):
        return -x * lg(x) - (1 - x) * lg(1 - x)

    assert d2_iv(F(1, 6), F(9, 64)).l > F("0.00385") * S
    assert d2_iv(F(1, 6), F(9, 256)).l > F("0.198") * S
    assert d2_iv(F(1, 6), F(9, 1024)).l > F("0.498") * S
    # Uniform linear-in-M bound for M >= 4: D_2(1/6 || 9/4^{M+1}) >= (M+1)/3 - (log_2 9)/6 - h_2(1/6) >= M/9.
    assert (F(5, 3) - lg(9) / 6 - h2_iv(F(1, 6))).l > F(4, 9) * S
    assert d2_iv(F(1, 6), F(3, 16)).l > F("0.0021") * S
    # Direct [ATG] sharpened binary-entropy threshold (k = ceil(B/6), B >= 60 => k/B <= 11/60):
    assert h2_iv(F(1, 6)).h < F("0.6501") * S
    assert (54000 * h2_iv(F(1, 6))).h < 35102 * S
    assert h2_iv(F(11, 60)).h < F("0.688") * S
    assert (F(40000, 54000) - h2_iv(F(11, 60))).l > F("0.052") * S
    print("    W_d exact 4th-moment (d=2..8) + exact affine fidelity (9/(4d))^h (51/307/26387 subspaces) + M>=2 onset & [ATG] h2 PASS")


# Small matrices. Exact tests below use Gaussian integers or dyadics with
# numerators well below 2^53. No eigensolver or tolerance in those tests.
def add(*matrices):
    return [[sum(col) for col in zip(*rows)] for rows in zip(*matrices)]


def scale(c, a):
    return [[c*x for x in row] for row in a]


def adj(a):
    return [[x.conjugate() for x in col] for col in zip(*a)]


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def kron(a,b):
    return [[x*y for x in row for y in line] for row in a for line in b]


def inner(x,y):
    return sum(a.conjugate()*b for a,b in zip(x,y))


def apply(a,x):
    return [sum(i*j for i,j in zip(row,x)) for row in a]


def det4(a):
    return sum(sign(sum(i > j for i,j in combinations(p,2))) *
               prod(a[i][j] for i,j in enumerate(p)) for p in permutations(range(4)))


def octahedron_bootstrap():
    eye = [[1,0],[0,1]]
    axes = [[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]]
    W = add(*axes)
    assert mm(W,W) == scale(3,eye)
    bp, bm = (add(eye,scale(s*1j,W)) for s in (1,-1))
    for b, step in ((bp,-1),(bm,1)):
        u = scale(.5,b)
        assert mm(adj(u),u) == eye
        for i,p in enumerate(axes):
            assert mm(mm(u,p),adj(u)) == axes[(i+step)%3]
    E = kron(eye,eye)
    swap = [E[i] for i in (0,2,1,3)]
    ww = kron(W,W)
    pair = scale(.5,add(kron(bp,bm),kron(bm,bp)))
    assert pair == add(E,ww)
    assert scale(2,swap) == add(E,*(kron(p,p) for p in axes))

    # Both characteristic polynomials have degree <=4 in each variable.
    # The 5 x 5 rational grid proves their equality for symbolic kappa.
    for k in (0,.25,.5,.75,1):
        T = add(scale(9+k,E), ww, scale(k,swap))
        b4 = add(scale(8+k,E),pair,scale(k,swap))
        b5, b6 = scale(0,E), scale(0,E)
        for p,q in product(axes, repeat=2):
            weight = 1+(k/2 if p == q else 0)
            effect = add(E,kron(p,q))
            branches = []
            for s in (-1,1):
                a,b = (scale(.5,add(eye,scale(s,r))) for r in (p,q))
                assert mm(a,a) == a and mm(b,b) == b
                branches.append(kron(a,b))
            assert effect == scale(2,add(*branches))
            b5 = add(b5,scale(weight,effect))
            b6 = add(b6,scale(2*weight,add(*branches)))
        assert T == b4 == b5 == b6
        for z in range(5):
            assert det4(add(T,scale(-z,E))) == (12+2*k-z)**2*(6+2*k-z)*(6-z)

    # Numerical, row-major vec. Swap each nonempty subset of the sites
    # and form the marginal independently by tracing out its complement.
    rnd = samples(9137)

    def randc():
        return complex(2*next(rnd)-1, 2*next(rnd)-1)

    for n in (2,3):
        d = 1 << n
        for _ in range(12):
            x = [randc() for i in range(d)]
            norm = sqrt(inner(x,x).real)
            x = [v/norm for v in x]
            xx = [a*b for a in x for b in x]
            rho = [a*b.conjugate() for a in x for b in x]
            random_c = [[randc() for j in range(d)] for i in range(d)]
            for c in (random_c,kron(bp,bm) if n == 2 else kron(kron(bp,bm),eye)):
                cd = adj(c)
                lhs = inner(xx,apply(kron(c,cd),xx))
                z = inner([v for row in cd for v in row],rho)
                assert abs(z-inner(x,apply(c,x))) < 1e-13
                assert abs(lhs-abs(z)**2) < 1e-13
            for mask in range(1,d):
                keep = [i for i in range(d) if i & mask == i]
                rest = [i for i in range(d) if not i & mask]
                mat = [[x[i|j] for j in rest] for i in keep]
                reduced = mm(mat,adj(mat))
                purity = sum(row[i] for i,row in enumerate(mm(reduced,reduced)))
                swapped = [x[a ^ ((a^b)&mask)]*x[b ^ ((a^b)&mask)]
                           for a,b in product(range(d), repeat=2)]
                assert abs(inner(xx,swapped)-purity) < 1e-13
    # Appendix G.4 explicit constructive face-interval constants:
    # Verify sigma = rho^2/Tr(rho^2) Bloch rescaling r_tilde = 2/(1+||r||_2^2) * r and
    # M(vec(rho)/||rho||_F) >= mu_0 = (sqrt(1 + d/2) - 1)^2 / 24 on 200 random states with |w(rho)| > 1.
    rnd_c = samples(13579)
    for _ in range(200):
        while True:
            rx, ry, rz = 2*next(rnd_c)-1, 2*next(rnd_c)-1, 2*next(rnd_c)-1
            r2 = rx*rx + ry*ry + rz*rz
            w_val = rx + ry + rz
            if r2 <= 1.0 and abs(w_val) > 1.05:
                break
        rho_c = scale(.5, add(eye, scale(rx, axes[0]), scale(ry, axes[1]), scale(rz, axes[2])))
        p_c = sum(mm(rho_c, rho_c)[i][i] for i in range(2)).real
        assert abs(p_c - (1 + r2)/2) < 1e-14
        sigma_c = scale(1/p_c, mm(rho_c, rho_c))
        fac = 2 / (1 + r2)
        assert fac >= 1.0 - 1e-15
        for idx_a, ax in enumerate(axes):
            r_sig = sum(mm(sigma_c, ax)[i][i] for i in range(2)).real
            assert abs(r_sig - fac*(rx, ry, rz)[idx_a]) < 1e-13
        phi_c = [rho_c[i][j]/sqrt(p_c) for i in range(2) for j in range(2)]
        m_phi = 1.0 - sum(abs(inner(phi_c, pauli(lbl, phi_c)))**4 for lbl in range(16))/4.0
        d_cap = 2*(w_val*w_val - 1.0)
        mu0_c = (sqrt(1.0 + d_cap/2.0) - 1.0)**2 / 24.0
        assert m_phi >= mu0_c - 1e-14
    # Outward-interval verification of Appendix G.4 narrow-window polynomial exponent gamma_e = Delta^2 / (18000 ln 2):
    # For 0 <= e < p_*, d <= 3/2, kappa <= 1, c <= 1 => Delta <= (3/16)(2^{mu0_max} - 1) < 6e-4, theta = Delta/4 < 1.5e-4,
    # N >= (1 - theta)^{8/Delta} n >= exp(-2/(1 - theta)) n > 0.135 n > n/10, and tail sum < (28e/225)/(1 - 28e/225) < 0.512 < 1.
    mu0_max_root = root(F(7, 4)) - 1
    mu0_max_iv = mu0_max_root * mu0_max_root / 24
    delta_max_iv = F(3, 16) * (pow2(mu0_max_iv) - 1)
    assert delta_max_iv.h < F(6, 10000) * S
    theta_max_iv = delta_max_iv / 4
    n_ratio_lb = pow2((-box(2) / (1 - theta_max_iv)) / LN2)
    assert n_ratio_lb.l > F("0.135") * S > F(1, 10) * S
    e_iv_boot = pow2(box(1) / LN2)
    r_tail_iv = F(28, 225) * e_iv_boot
    assert r_tail_iv.h < F("0.34") * S and (r_tail_iv / (1 - r_tail_iv)).h < F("0.512") * S < S
    for num_t, den_t in ((1, 7), (1, 1000), (3, 10000), (7, 50000)):
        for N_test in range(1, 201):
            ceil_part = -(-(N_test * (den_t - num_t)) // den_t)
            floor_part = (N_test * num_t) // den_t
            assert ceil_part + floor_part == N_test
    # Appendix G.5 complete (G1) classification & all-copy obstruction:
    # (1) Single-block two-sided vs one-sided traceless witnesses on rho = 1/4 |0><0| x F+ + 3/4 |1><1| x I/2:
    #     sigma = I/2 - rho in S_1 (complementary block Bloch l1-norm = 1/sqrt(3) < 1) blocks every
    #     two-sided absolute-value traceless witness (Appendix G.5), whereas one-sided W_0 = |0><0| x (X+Y+Z) - (1/2) Z x I
    #     has Tr(W_0 rho) = (1+sqrt(3))/4 > 1/2 = max_{tau in STAB_2} Tr(W_0 tau) (while max |Tr(W_0 tau)| = 3/2).
    f_plus = scale(.5, add(eye, scale(1/sqrt(3), W)))
    comp_blk = scale(1/3, add(scale(2, eye), scale(-1, f_plus)))
    bloch_l1 = sum(abs(sum(row[i] for i,row in enumerate(mm(comp_blk, ax))).real) for ax in axes)
    assert abs(bloch_l1 - 1/sqrt(3)) < 1e-14 and bloch_l1 < 1
    P0 = [[1,0],[0,0]]
    P1 = [[0,0],[0,1]]
    rho0_blk = scale(.25, f_plus)
    rho1_blk = scale(.75, scale(.5, eye))
    rho_2q = add(kron(P0, rho0_blk), kron(P1, rho1_blk))
    sig_2q = add(scale(.5, E), scale(-1, rho_2q))
    W_0 = add(kron(P0, W), scale(-.5, kron(axes[2], eye)))
    assert W_0 == adj(W_0) and sum(W_0[i][i] for i in range(4)) == 0
    tr_w0_rho = sum(mm(W_0, rho_2q)[i][i] for i in range(4)).real
    tr_w0_sig = sum(mm(W_0, sig_2q)[i][i] for i in range(4)).real
    assert abs(tr_w0_rho - (1 + sqrt(3))/4) < 1e-14 and abs(tr_w0_sig + tr_w0_rho) < 1e-14
    stab2_all = all_stabilizer_states(2)
    assert len(stab2_all) == 60
    w0_ev = [inner(st, apply(W_0, st)).real / numerator(st, 0) for st in stab2_all]
    assert abs(max(w0_ev) - .5) < 1e-14 and abs(min(w0_ev) + 1.5) < 1e-14
    # (2) Complete exhaustive 2-qubit check of (G1) across ALL nonempty linear subspaces V <= F_2^4 (m=1,2,3,4):
    #     m=1: 30 signed Paulis (all satisfy W^2=I and magic(vec(I+iW))=0);
    #     m=2: 160 anticommuting solutions (0 commuting; all satisfy W^2=3I and magic(vec(I+iW))=0);
    #     m=3: 0 solutions to W^2=7I (across all 15 * 2^7 = 1920 sign choices);
    #     m=4: 0 solutions to W^2=15I (across all 2^15 = 32768 sign choices via exact Pauli algebra).
    p1_mats = [eye, axes[2], axes[0], axes[1]]  # I, Z, X, Y
    p2_mats = [kron(p1_mats[((i>>3)&1)*2 + ((i>>1)&1)],
                    p1_mats[((i>>2)&1)*2 + (i&1)]) for i in range(16)]
    def sp2(a, b):
        return (popcount((a >> 2) & (b & 3)) + popcount((a & 3) & (b >> 2))) & 1
    def vec_is_stab_4q(Wm):
        # Entries of I + i*Wm are small Gaussian integers; check magic(vec(I + i*Wm)) == 0.
        iv = [E[r][c] + 1j*Wm[r][c] for r in range(4) for c in range(4)]
        return magic(iv) == 0
    found_m1 = 0
    for a in range(1, 16):
        for sgn in (-1, 1):
            Wm = scale(sgn, p2_mats[a])
            assert mm(Wm, Wm) == E and vec_is_stab_4q(Wm)
            found_m1 += 1
    assert found_m1 == 30
    sub2 = {tuple(sorted((0, a, b, a ^ b))) for a in range(1, 16) for b in range(a+1, 16)}
    assert len(sub2) == 35
    found_m2_anti = found_m2_comm = 0
    for V in sub2:
        T = V[1:]
        anti = (sp2(T[0], T[1]) == 1)
        for signs in product((-1, 1), repeat=3):
            Wm = [[sum(signs[t]*p2_mats[T[t]][r][c] for t in range(3)) for c in range(4)] for r in range(4)]
            W2 = mm(Wm, Wm)
            if all(abs(W2[r][c] - (3 if r == c else 0)) < 1e-12 for r in range(4) for c in range(4)):
                assert vec_is_stab_4q(Wm)
                if anti:
                    found_m2_anti += 1
                else:
                    found_m2_comm += 1
    assert found_m2_anti == 160 and found_m2_comm == 0
    found_m3 = 0
    for normal in range(1, 16):
        T = [v for v in range(1, 16) if sp2(v, normal) == 0]
        assert len(T) == 7
        for signs in product((-1, 1), repeat=7):
            Wm = [[sum(signs[t]*p2_mats[T[t]][r][c] for t in range(7)) for c in range(4)] for r in range(4)]
            W2 = mm(Wm, Wm)
            if all(abs(W2[r][c] - (7 if r == c else 0)) < 1e-12 for r in range(4) for c in range(4)):
                found_m3 += 1
    assert found_m3 == 0
    # m=4 (T = {1..15}): exact commuting-pair sign product for P_1 in W^2 (3 commuting pairs => sum in {+-1,+-3} != 0).
    pairs_c1 = []
    for a in range(2, 16):
        b = a ^ 1
        if a < b and sp2(a, b) == 0:
            prod_ab = mm(p2_mats[a], p2_mats[b])
            p1_ref = p2_mats[1]
            # Extract exact sign (+1 or -1) such that P_a P_b = sigma * P_1.
            nz_r, nz_c = next((r, c) for r in range(4) for c in range(4) if p1_ref[r][c] != 0)
            sig_ab = int((prod_ab[nz_r][nz_c] / p1_ref[nz_r][nz_c]).real)
            assert prod_ab == scale(sig_ab, p1_ref)
            pairs_c1.append((a - 1, b - 1, sig_ab))
    assert len(pairs_c1) == 3
    found_m4 = 0
    for mask in range(1 << 15):
        coeff = sum(sign((mask >> i) & 1) * sign((mask >> j) & 1) * sg for i, j, sg in pairs_c1)
        if coeff == 0:
            found_m4 += 1
    assert found_m4 == 0
    # (3) Full 16x16 matrix construction of 4-qubit traceless (non-G1) witness W_tr and rho^{\otimes 2}
    #     in flag-first ordering (F1, F2; D1, D2), plus exhaustive verification over ALL 36,720 4-qubit stabilizer states:
    #     Tr(W_tr) = 0, Tr(W_tr rho^{\otimes 2}) = (4 + 3*sqrt(3))/8 > 1 = max_{s in STAB_4} |<s|W_tr|s>|.
    W_tr = add(
        scale(-1, kron(kron(P0, P0), E)),
        kron(kron(P1, P1), E),
        kron(kron(P0, P1), kron(W, eye)),
        kron(kron(P1, P0), kron(eye, W)),
    )
    assert W_tr == adj(W_tr) and sum(W_tr[i][i] for i in range(16)) == 0
    rho2_4q = add(
        kron(kron(P0, P0), kron(rho0_blk, rho0_blk)),
        kron(kron(P0, P1), kron(rho0_blk, rho1_blk)),
        kron(kron(P1, P0), kron(rho1_blk, rho0_blk)),
        kron(kron(P1, P1), kron(rho1_blk, rho1_blk)),
    )
    tr_wtr_rho2 = sum(mm(W_tr, rho2_4q)[i][i] for i in range(16))
    assert abs(tr_wtr_rho2.imag) < 1e-15 and abs(tr_wtr_rho2.real - (4 + 3*sqrt(3))/8) < 1e-14
    assert ((4 + 3*root(3))/8).l > S
    W_tr_nz = [[(c, W_tr[r][c]) for c in range(16) if W_tr[r][c] != 0] for r in range(16)]
    ph_tbl = (1, 1j, -1, -1j)
    stab4_cnt = 0
    attained_pos = attained_neg = False
    for k_dim, anchor, basis, elems in all_affine_subspaces(4):
        norm_s = 1 << k_dim
        pairs = [(a, b) for a in range(k_dim) for b in range(a + 1, k_dim)]
        elem_to_u = {x: u for u, x in enumerate(elems)}
        edges_u = [(u, elem_to_u[c], val) for u, r in enumerate(elems)
                   for c, val in W_tr_nz[r] if c in elem_to_u]
        for qmask in range(1 << len(pairs)):
            q_phase = [0] * norm_s
            for u in range(norm_s):
                p = 0
                for idx_p, (a, b) in enumerate(pairs):
                    if ((qmask >> idx_p) & 1) and ((u >> a) & 1) and ((u >> b) & 1):
                        p ^= 1
                q_phase[u] = p
            for lvec in product(range(4), repeat=k_dim):
                amps = [ph_tbl[(2*q_phase[u] + sum(lvec[a]*((u >> a) & 1) for a in range(k_dim))) & 3]
                        for u in range(norm_s)]
                val = sum(amps[u].conjugate() * w_e * amps[v] for u, v, w_e in edges_u)
                assert val.imag == 0
                ival = int(val.real)
                assert abs(ival) <= norm_s
                if ival == norm_s:
                    attained_pos = True
                elif ival == -norm_s:
                    attained_neg = True
                stab4_cnt += 1
    assert stab4_cnt == 36720 and attained_pos and attained_neg
    print("    octahedron_bootstrap: constructive mu_0 + 2q (G1) m=1..4 + 60-STAB_2 W_0 + 16x16 W_tr on 36720 STAB_4 PASS")


def adjacency(n, edges):
    rows = [0]*n
    for i,j in edges:
        rows[i] |= 1 << j
        rows[j] |= 1 << i
    return tuple(rows)


def simple_graphs(n):
    pairs = list(combinations(range(n),2))
    for mask in range(1 << len(pairs)):
        yield adjacency(n, (e for i,e in enumerate(pairs) if (mask >> i) & 1))


def canon_graph_key(g):
    """Label-independent canonical key via equitable partition refinement + individualization."""
    n = len(g)

    def refine(colors, num_colors):
        while num_colors < n:
            sigs = []
            for v in range(n):
                counts = [0] * num_colors
                nbr = g[v]
                while nbr:
                    lsb = nbr & -nbr
                    counts[colors[lsb.bit_length() - 1]] += 1
                    nbr ^= lsb
                sigs.append((colors[v], tuple(counts)))
            uniq = sorted(set(sigs))
            m = len(uniq)
            if m == num_colors:
                return colors, num_colors
            rank = {s: i for i, s in enumerate(uniq)}
            colors = [rank[s] for s in sigs]
            num_colors = m
        return colors, num_colors

    def dfs(colors, num_colors, best):
        if num_colors == n:
            perm = [0] * n
            for v, c in enumerate(colors):
                perm[c] = v
            key = 0
            bit = 0
            for i in range(n):
                row = g[perm[i]]
                for j in range(i + 1, n):
                    if (row >> perm[j]) & 1:
                        key |= 1 << bit
                    bit += 1
            return key if best is None or key < best else best
        counts = [0] * num_colors
        for c in colors:
            counts[c] += 1
        target_c = next(c for c, cnt in enumerate(counts) if cnt > 1)
        members = [v for v, c in enumerate(colors) if c == target_c]
        skipped = [False] * len(members)
        for i, v in enumerate(members):
            if skipped[i]:
                continue
            for j in range(i + 1, len(members)):
                u = members[j]
                if (g[v] & ~(1 << u)) == (g[u] & ~(1 << v)):
                    skipped[j] = True
            nxt = [c + 1 if c > target_c else (target_c + 1 if c == target_c and w != v else c)
                   for w, c in enumerate(colors)]
            rc, rm = refine(nxt, num_colors + 1)
            best = dfs(rc, rm, best)
        return best

    c0, m0 = refine([0] * n, 1)
    return dfs(c0, m0, None)


def local_comp(g, center):
    t = g[center]
    return tuple(row ^ (t ^ (1 << j)) if (t >> j) & 1 else row for j, row in enumerate(g))


def lc_classes_up_to(max_m):
    """Inductively generate all connected graph LC classes through max_m+1 vertices."""
    reps = [(0,)]
    by_m = {}
    for m in range(1, max_m + 1):
        n = m + 1
        visited = set()
        next_reps = []
        for H in reps:
            for S in range(1, 1 << m):
                G = tuple(H[j] | (((S >> j) & 1) << m) for j in range(m)) + (S,)
                key = canon_graph_key(G)
                if key in visited:
                    continue
                next_reps.append(G)
                visited.add(key)
                stack = [G]
                while stack:
                    cur = stack.pop()
                    for v in range(n):
                        nxt = local_comp(cur, v)
                        nk = canon_graph_key(nxt)
                        if nk not in visited:
                            visited.add(nk)
                            stack.append(nxt)
        reps = next_reps
        if m >= 2:
            by_m[m] = (reps, len(visited))
    return by_m


# Pairs encode a+b*sqrt(7). Sign by squaring only if the signs disagree.
def qsign(x):
    a,b = x
    if not a or not b or a*b > 0:
        return int(a+b > 0)-int(a+b < 0)
    return (1 if a > 0 else -1)*(1 if a*a > 7*b*b else -1)


def qmul(x,y):
    a,b = x
    c,d = y
    return a*c+7*b*d, a*d+b*c


def qsub(x,y):
    return x[0]-y[0], x[1]-y[1]


def qabs(x):
    return x if qsign(x) >= 0 else (-x[0],-x[1])


def radical(k):
    a = 7**(k//2)
    return (0,a) if k % 2 else (a,0)


def graph_terms(g, out):
    # Reorder inputs first. General signs alpha.x+beta.z+d.(x&z)
    # reduce to ell.x+d.(x&z), up to a sign depending on x_out only.
    m = len(g)-1
    mask = (1 << m)-1
    order = [i for i in range(m+1) if i != out]+[out]
    rows = [sum(((g[i] >> j) & 1) << k for k,j in enumerate(order)) for i in order]
    terms = []
    for u in range(2 << m):
        v = linear(rows,u)
        degree = sum(popcount(row & u) for i,row in enumerate(rows) if (u >> i) & 1)
        assert not (degree % 2 or dot(u,v))
        phase = sign((degree+popcount(u&v))//2)
        label = (u >> m)+2*(v >> m)
        w = popcount((u|v)&mask)
        u_i = u & mask
        uv_i = (u & v) & mask
        terms.append((label, w, u_i, uv_i, phase))
    return terms, rows[m]


def graph_max(m, reps, wheel_key, target, expected_reduced, expected_hits):
    # Fast integer Walsh-Hadamard evaluation keeping BOTH ell and ell^flip
    # to verify the audited sign redundancy across all full sign-included configs.
    n_len = 1 << m
    signs = [sign(popcount(i)) for i in range(n_len)]
    t0, t1 = target
    hits = ties = cases = 0
    for g in reps:
        is_wheel = (wheel_key is not None and canon_graph_key(g) == wheel_key)
        for out in range(m+1):
            terms, flip = graph_terms(g,out)
            assert flip
            bins = [(2*p+((m-w)&1), u_i, uv_i, ph*7**((m-w)//2))
                    for p,w,u_i,uv_i,ph in terms]
            for d in range(n_len):
                A = [[0]*n_len for _ in range(8)]
                for b_idx, u_i, uv_i, val in bins:
                    A[b_idx][u_i] += val*signs[d & uv_i]
                W = [walsh(row) for row in A]
                A0, A1, A2, A3, A4, A5, A6, A7 = W
                for ell in range(n_len):
                    den = (A0[ell], A1[ell])
                    assert qsign(den) > 0
                    c0 = qabs((A2[ell], A3[ell]))
                    c1 = qabs((A4[ell], A5[ell]))
                    c2 = qabs((A6[ell], A7[ell]))
                    mate = ell ^ flip
                    if mate < ell:
                        assert (A0[mate], A1[mate]) == den
                        assert qabs((A2[mate], A3[mate])) == c0
                        assert qabs((A4[mate], A5[mate])) == c1
                        assert qabs((A6[mate], A7[mate])) == c2
                    least = c0
                    if qsign(qsub(c1, least)) < 0:
                        least = c1
                    if qsign(qsub(c2, least)) < 0:
                        least = c2
                    total = (c0[0]+c1[0]+c2[0], c0[1]+c1[1]+c2[1])
                    num = qsub(total, qmul((3,-1), least))
                    diff = qsub(qmul(num, t1), qmul(den, t0))
                    assert qsign(diff) <= 0
                    if diff == (0,0):
                        hits += 1
                    cases += 1
                    if num == den:
                        ties += 1
                        assert is_wheel and m == 5
                        polys = [[0]*(m+1) for _ in range(4)]
                        for h,w,u_i,uv_i,ph in terms:
                            polys[h][w] += ph*signs[d & uv_i]*signs[ell & u_i]
                        assert polys[0] == [1,0,0,0,15,0]
                        for poly in polys[1:]:
                            assert [v*sign(int(poly[3]<0)) for v in poly] == [0,0,0,10,0,-6]
    assert cases == 2*expected_reduced and hits == expected_hits
    assert ties == (24 if m == 5 else 0)
    print("    m=%d LC=%d full=%d reduced=%d max=%s/%s hits=%d ties=%d" %
          (m,len(reps),cases,cases//2,target[0],target[1],hits,ties))


def repetition_parity():
    # Appendix G.7 repetition projection. At t=1/(1+u), dividing the edge gap by t^m
    # gives max(|Re|,|Im|)(1+i)^m - u^m. Since (1+i)^2=2i, every
    # two steps double the peak for all m. Z's numerator is >= m*t.
    assert (1+1j)**2 == 2j
    x,y = 1,0
    previous = ((1,0),(1,0))
    for m in range(1,65):
        x,y = x-y,x+y
        peak = 1 << (m//2)
        assert max(abs(x),abs(y)) == peak and (x*y == 0) == (m%2 == 0)
        if m < 2:
            continue
        threshold = 1/(1+pow2(F(m//2,m)))
        assert threshold.l > (1/root(7)).h
        assert peak**2 <= 2**m <= m*m*3**(m-1)
        assert (peak**2 == 2**m) == (m%2 == 0)
        # Independent rational bracketing of the root in the physical range.
        lo,hi = F(threshold.l,S), F(threshold.h,S)
        assert peak*lo**m < (1-lo)**m and peak*hi**m > (1-hi)**m
        for t in (F(1,3),lo,hi,F(1,2)):
            plus, minus = (1+t)**m, (1-t)**m
            D = (plus+minus)/2
            coords = sorted((abs(x)*t**m,abs(y)*t**m,(plus-minus)/2))
            assert sum(coords[1:])-D == peak*t**m-minus
        if m < 3:
            continue
        # Appendix G.7 single-parity bound after multiplying by sqrt(7)^m. For a>=2, the
        # endpoint gap at fixed a is t^a(1-t^b)(1-t^(m-a-b)).
        # For a=0 it is t(1-t^(b-1))(1-t^(m-b-1)).
        # At most one logical axis can be pure Z. The resulting bound
        # increases in t and decreases in m for every 0<t<=1/sqrt(7).
        powers = [radical(m-i) for i in range(m+1)]
        pure = tuple(map(sum,zip(powers[1],powers[m-1])))
        other = tuple(map(sum,zip(powers[2],powers[m])))
        assert qsign(qsub(pure,other)) > 0
        for a in range(0,m+1,2):
            for b in range(m-a+1):
                if a == 0 and b in (0,m):
                    continue
                cap = pure if a == 0 else other
                for s in (-1,1):
                    val = qsub(powers[a+b],qmul((s,0),powers[m-b]))
                    assert qsign(qsub(cap,qabs(val))) >= 0
        num = tuple(i+2*j for i,j in zip(pure,other))
        den = qsub(powers[0],powers[m])
        assert qsign(den) > 0 and qsign(qsub(den,num)) > 0
        assert qsign(qsub(qmul(previous[0],den),qmul(previous[1],num))) > 0
        previous = num,den


def distill_nogo_small():
    # Pure-Python FWHT exact Z[sqrt(7)] verification through m <= 6 (see
    # verify_distill_m8.cpp for exhaustive m <= 8 across all 273,579,568 configs).
    by_m = lc_classes_up_to(6)
    specs = (
        (2,   2,  1, ((1,1),(4,0)),    24,    24),
        (3,   6,  2, ((10,1),(0,5)),   256,   64),
        (4,  21,  4, ((1,8),(23,0)),   2560,  160),
        (5, 112, 11, ((1,0),(1,0)),    33792, 24),
        (6, 853, 26, ((1,55),(148,0)), 372736, 896),
    )
    wheel_g = adjacency(6, [(j,(j+1)%5) for j in range(5)] + [(j,5) for j in range(5)])
    wheel_canon = canon_graph_key(wheel_g)
    for m, exp_unlab, exp_lc, target, exp_red, exp_hits in specs:
        reps, unlab = by_m[m]
        assert unlab == exp_unlab and len(reps) == exp_lc
        wheel_rep_key = None
        if m == 5:
            for g in reps:
                orb = {canon_graph_key(g)}
                stack = [g]
                while stack:
                    cur = stack.pop()
                    for v in range(6):
                        nxt = local_comp(cur, v)
                        nk = canon_graph_key(nxt)
                        if nk not in orb:
                            orb.add(nk)
                            stack.append(nxt)
                if wheel_canon in orb:
                    wheel_rep_key = canon_graph_key(g)
                    break
            assert wheel_rep_key is not None
        graph_max(m, reps, wheel_rep_key, target, exp_red, exp_hits)
    repetition_parity()


def walsh(values):
    a = list(values)
    step = 1
    while step < len(a):
        for i in range(0,len(a),2*step):
            for j in range(i,i+step):
                a[j],a[j+step] = a[j]+a[j+step], a[j]-a[j+step]
        step *= 2
    return a


def paired_rounding():
    # Output labels contain seven independent z bits (z_7 is their XOR), parity bit b, and selector h.
    # Verify the forward operators A_{Z_i} = U Z_i U^\dagger directly in output coordinates out = (z&127)|(b<<7)|(h<<8).
    images = set()
    cols = [[0]*2048 for _ in range(8)]
    for h,x in product(range(8),range(256)):
        b = popcount(x) & 1
        z = x ^ (b << h)
        assert dot(z,255) == 0
        out = (z&127) | (b<<7) | (h<<8)
        images.add(out)
        for i in range(8):
            cols[i][out] = sign(x >> i)
    assert images == set(range(2048))
    assert all(prod(cols[i][out] for i in range(8)) == sign(out >> 7) for out in range(2048))
    q_masks = [1 << i for i in range(7)] + [127]
    xor_all = 0
    for qm in q_masks:
        xor_all ^= qm
    assert xor_all == 0  # prod_{i=1}^8 Q_i = I
    for i,col in enumerate(cols):
        spectrum = walsh(col)
        assert spectrum[q_masks[i]] == 1792
        assert Counter(map(abs,spectrum)) == {0:2032,256:15,1792:1}
        assert sum(x*x for x in spectrum) == 2048**2
        defect = 1-F(sum(x**4 for x in spectrum),2048**4)
        assert defect == F(105,256) < 1-F(7,8)**4 < F(1,2)

    # Block parity phase exp(i pi Z^ell/8). Compute parity on a balanced
    # CNOT tree, rotate, then uncompute. Only I and Z^ell occur per block.
    # Each X_i anticommutes, with two squared Pauli coefficients 1/2.
    for ell in range(1,129):
        wires = [1 << j for j in range(ell)]
        layers = []
        step = 1
        while step < ell:
            pairs = [(j,j+step) for j in range(0,ell-step,2*step)]
            layers.append(pairs)
            for u,v in pairs:
                wires[u] ^= wires[v]
            step *= 2
        assert len(layers) == (ell-1).bit_length()
        assert wires[0] == (1 << ell)-1
        assert all(dot(wires[0],1 << i) for i in range(ell))
        if ell <= 12:
            # sqrt(2) times the phase ratio for an X flip at any site.
            phases = [1-1j*sign(dot(wires[0],x)) for x in range(1 << ell)]
            coeffs = walsh(phases)
            squares = [F(int((z*z.conjugate()).real),2*4**ell) for z in coeffs if z]
            assert squares == [F(1,2)]*2 and 1-sum(v*v for v in squares) == F(1,2)
        for layer in reversed(layers):
            for u,v in layer:
                wires[u] ^= wires[v]
        assert wires == [1 << j for j in range(ell)]
        for n in (ell,ell**2,ell**2+1):
            blocks = [min(ell,n-i) for i in range(0,n,ell)]
            assert len(blocks) == ceildiv(n,ell)
            assert sum(blocks)*(1-2*F(1,2)**2) == F(n,2)
    for delta in (F(0),F(1,10**12),F(1,7),F(11,25),F(999,1000)):
        eps = root(1+delta)-1
        err = eps*(2+eps)
        assert eps.l >= 0 and err.l <= delta*S <= err.h and err.h-err.l < 20
    assert (root(F(36,25))-1).l == S//5
    assert -F(1,4)+2*F(1,4)**2 == -F(1,8)


def contractions_renyi():
    # Unitary with ordered layers on 12, 23, 01. S=01, T=012.
    # Columns are indexed by inputs with bit 0 least significant.
    def rotate(v, x, z, t):
        p = pauli(x + len(v)*z, v)
        return [cos(t)*a+1j*sin(t)*b for a,b in zip(v,p)]

    U = []
    for j in range(16):
        v = [int(i==j) for i in range(16)]
        v = rotate(v,2,4,.37)
        v = rotate(v,12,0,.44)
        U.append(rotate(v,0,3,.24))
    # Build W from conjugating X0 through just the final ZZ rotation.
    W = []
    for j in range(4):
        v = rotate([int(i==j) for i in range(4)],0,3,-.24)
        v = rotate(pauli(1,v),0,3,.24)
        W.append([(int(i==j)+1j*v[i])/sqrt(2) for i in range(4)])
    prob = 0
    for a,b,x,y in product(range(2),range(2),range(4),range(4)):
        # Directly contract the two Choi input indices with (I+iX)/sqrt(2).
        block = []
        for i,j in product(range(4),repeat=2):
            value = sum((U[k+8*a][i+4*x]+1j*U[(k^1)+8*a][i+4*x])
                        *U[k+8*b][j+4*y].conjugate() for k in range(8))
            block.append(value/(16*sqrt(16)))
        local = [W[j][i] for i,j in product(range(4),repeat=2)]
        coeff = sum(u.conjugate()*v for u,v in zip(local,block))/4
        assert max(abs(v-coeff*u) for u,v in zip(local,block))<1e-13
        prob += sum(abs(v)**2 for v in block)
    assert abs(prob-1/64)<1e-13

    # Five-site pure preparation. The first layer acts on 12,34,
    # then 01,23, giving R=01, B=23, C=4 for initial site 0.
    psi = [1]+[0]*31
    for mask,angle in ((6,.19),(24,.43),(3,.37),(12,.51)):
        psi = rotate(psi,mask,0,angle)
    def entry(i,b,k):
        return psi[i+4*b+16*k]
    def marginal(i,j,k,l):
        return sum(entry(i,b,k)*entry(j,b,l).conjugate() for b in range(4))
    prob = 0
    for i,j,k,l in product(range(4),range(4),range(2),range(2)):
        value = marginal(i,j,k,l)
        r = sum(marginal(i,j,t,t) for t in range(2))
        c = sum(marginal(t,t,k,l) for t in range(4))
        assert abs(value-r*c)<1e-13
        prob += abs(value/2)**2
    assert 1/16-1e-13 <= prob <= 1/4+1e-13

    # Independent random blocks with arbitrary within-block correlations.
    # Each color picks one bit per block, giving joint independence.
    rnd = samples(23789)

    def entropy(p):
        return 2*log2(sum(sqrt(v) for v in p))

    for s,blocks,trial in product(range(1,4),range(1,4),range(8)):
        g = s*blocks
        masses = [1]
        for _ in range(blocks):
            weights = [int(20*next(rnd)) for j in range(1 << s)]
            weights[0] += 10**trial
            masses = [w*v for w in weights for v in masses]
        total = sum(masses)
        p = [w/total for w in masses]
        ones = [sum(masses[x] for x in range(1 << g) if x & (1 << i)) for i in range(g)]
        for color in range(s):
            rows = [1 << i for i in range(color,g,s)]
            joint = [0]*(1 << blocks)
            for x,w in enumerate(masses):
                joint[linear(rows,x)] += w
            for y,w in enumerate(joint):
                factors = [ones[j] if (y >> k)&1 else total-ones[j]
                           for k,j in enumerate(range(color,g,s))]
                assert w*total**(blocks-1) == prod(factors)
        mu = sum(ones)/total
        hp = entropy(p)
        for z in (1.01,1.5,2,4,1+next(rnd)*5):
            moment = sum(v*z**popcount(i) for i,v in enumerate(p))
            rhs = g*log2(1+1/z)+(z**s-1)*mu/(s*log(2))
            assert hp <= log2(moment)+g*log2(1+1/z)+1e-13
            assert log(moment) <= (z**s-1)*mu/s+1e-13
            assert hp <= rhs+1e-13
        # Random full-rank linear coarsening followed by a conditional split.
        gp = trial % (g+1)
        N = g+trial%3
        rows = [(1 << i) | int(next(rnd)*(1 << i)) for i in range(gp)]
        coarse = [0]*(1 << gp)
        for i,v in enumerate(p):
            coarse[linear(rows,i)] += v
        q = []
        for v in coarse:
            w = [next(rnd) for _ in range(1 << (N-gp))]
            norm = sum(w)
            split = [v*t/norm for t in w]
            assert abs(sum(split)-v) < 1e-13
            q.extend(split)
        assert len(q) == 1 << N and abs(sum(q)-1) < 1e-13
        assert entropy(coarse) <= hp+1e-13
        assert entropy(q) <= entropy(coarse)+N-gp+1e-13
        assert entropy(q) <= hp+N-gp+1e-13

    # Unconditional local-to-global M_2 lemma (Appendix C.2):
    # Depth-2 4-qubit brickwork on (0,1), (2,3) then (1,2) creates genuine 4-qubit entanglement
    # while keeping backward cones Back({0})={0,1} and Back({3})={2,3} disjoint, so rho_{0,3} = rho_0 x rho_3.
    def comm_bit_4q(q_lbl, p_lbl):
        qx, qz = q_lbl & 15, q_lbl >> 4
        px, pz = p_lbl & 15, p_lbl >> 4
        return (popcount(qx & pz) + popcount(qz & px)) & 1

    single_q0 = (1, 16, 17)    # X_0, Z_0, Y_0
    single_q3 = (8, 128, 136)  # X_3, Z_3, Y_3
    for _ in range(12):
        phi4 = [1.0 + 0j] + [0j]*15
        for mask_x, mask_z in ((1, 2), (2, 1), (4, 8), (8, 4), (3, 0), (12, 0), (6, 0), (2, 4), (4, 2)):
            phi4 = rotate(phi4, mask_x, mask_z, (2*next(rnd) - 1)*pi)
        r_vals = [inner(phi4, pauli(lbl, phi4)).real for lbl in range(256)]
        p_dist = [v*v / 16.0 for v in r_vals]
        assert abs(sum(p_dist) - 1.0) < 1e-13
        two_neg_m2 = sum(v**4 for v in r_vals) / 16.0
        m2_val = -log2(two_neg_m2)
        for p0, p3 in product(single_q0, single_q3):
            t0, t3, t03 = r_vals[p0], r_vals[p3], r_vals[p0 ^ p3]
            assert abs(t03 - t0*t3) < 1e-13  # joint factorization rho_{0,3} = rho_0 x rho_3
            e0 = sum(p_dist[q]*sign(comm_bit_4q(q, p0)) for q in range(256))
            e3 = sum(p_dist[q]*sign(comm_bit_4q(q, p3)) for q in range(256))
            e03 = sum(p_dist[q]*sign(comm_bit_4q(q, p0) ^ comm_bit_4q(q, p3)) for q in range(256))
            assert abs(e0 - t0*t0) < 1e-13 and abs(e3 - t3*t3) < 1e-13 and abs(e03 - t0*t0*t3*t3) < 1e-13
            rhs = (1.0 - 0.5*t0*t0*(1.0 - t0*t0))*(1.0 - 0.5*t3*t3*(1.0 - t3*t3))
            assert two_neg_m2 <= rhs + 1e-13
            assert m2_val + 1e-13 >= (t0*t0*(1.0 - t0*t0) + t3*t3*(1.0 - t3*t3)) / (2.0*log(2))


def symplectic():
    # Enumerate all Lagrangians for ell <= 3.
    for ell in range(4):
        size = 1<<ell
        def pairing(x,y):
            return (popcount((x%size)&(y//size))+
                    popcount((y%size)&(x//size)))%2
        spaces = set()
        for basis in combinations(range(1,size*size),ell):
            if any(pairing(x,y) for x,y in combinations(basis,2)):
                continue
            space = span(basis)
            if len(space)==size:
                spaces.add(frozenset(space))
        assert len(spaces) == prod(1+2**j for j in range(1,ell+1)) == (1,3,15,135)[ell]
        if ell:
            counts = Counter(x for space in spaces for x in space if x)
            assert len(counts)==size*size-1
            assert all(v*(size+1)==len(spaces) for v in counts.values())
        else:
            assert spaces == {frozenset([0])}

    # The matching Laplacian has equal columns within each pair.
    # Check its Lagrangian graph, support and the cancelled phase.
    for m in range(1,6):
        n = 2*m
        cols = [3 << (2*(i//2)) for i in range(n)]
        labels = [col | (1 << (n+i)) for i,col in enumerate(cols)]
        assert len(span(labels)) == 1 << n
        assert all(dot(col,1 << j) == dot(cols[j],1 << i)
                   for i,col in enumerate(cols) for j in range(n))
        support = span(cols)
        assert len(support) == 1 << m and all(linear(cols,x) == 0 for x in support)
        angles = [t for i in range(m) for t in (i+1,-i-1)]
        assert all(sum(t*sign(x >> i) for i,t in enumerate(angles)) == 0 for x in support)


def phases():
    cs = [1,1,1,1j]
    ccz = [1]*7+[-1]
    assert magic(cs)==F(9,16) and magic(ccz)==F(21,32)
    assert Counter(numerator(cs,k) for k in range(16))=={4:1,2:10,-2:2,0:3}
    # Floating-point checks on actual truncated phase digits.
    for n in range(3,10):
        for k in range(1,n+1):
            values = []
            for x in range(1<<n):
                angles = [2*pi*((x%2**j)>>max(0,j-k))/2**min(j,k)
                          for j in range(1,n+1)]
                if k <= 2:
                    assert all(abs(sin(2*t)) < 1e-13 for t in angles)
                else:
                    assert (abs(sin(2*angles[2])) > .5) == bool(x & 1)
                value = sum(sin(2*t)**2/4 for t in angles)
                low = x % (1 << (n-2))
                if k == 3:
                    assert abs(value-popcount(low)/4) < 1e-13
                if k >= 3:
                    assert (value < 1e-13) == (low == 0)
                values.append(value)
            assert abs(sum(values)/len(values)-(0 if k<=2 else (n-2)/8)) < 1e-12
            c = 0.5
            if k>=3:
                assert sum(2**(-c*x) for x in values)/len(values) <= (
                    (1+2**(-c/4))/2)**(n-2)+1e-12
    for n in range(4,42,2):
        assert all(((n-2*w-8)**2-(n-2*w)**2)%32==0 for w in range(n-3))


def gate(v, j, u):
    bit = 1 << j
    return [u[(x >> j)&1][0]*v[x & ~bit]+u[(x >> j)&1][1]*v[x | bit]
            for x in range(len(v))]


def mixer(theta):
    return [[cos(theta),-1j*sin(theta)],[-1j*sin(theta),cos(theta)]]


def graph_edges(g):
    return [(i,j) for i,j in combinations(range(len(g)),2) if g[i] & (1 << j)]


def bloch_test(g, rnd):
    # Arbitrary ZZ weights, local fields, mixers and U(2) Euler angles.
    n = len(g)
    d = 1 << n

    def angle():
        return (2*next(rnd)-1)*pi

    weights = [(i,j,angle()) for i,j in graph_edges(g)]
    fields = [angle() for _ in g]
    state = []
    for x in range(d):
        z = [sign(x >> i) for i in range(n)]
        cost = sum(t*z[i]*z[j] for i,j,t in weights)+sum(a*b for a,b in zip(fields,z))
        state.append(exp(-1j*cost)/sqrt(d))

    def bloch(v, i):
        b = 1 << i
        return [inner(v,pauli(k,v)) for k in (b,b+d*b,d*b)]

    lengths = []
    for v in range(n):
        r = prod(cos(2*t) for i,j,t in weights if v in (i,j))
        lengths.append(abs(r))
        x,y,z = bloch(state,v)
        assert abs(x-r*cos(2*fields[v])) < 1e-13
        assert abs(y-r*sin(2*fields[v])) < 1e-13 and abs(z) < 1e-13
    for j in range(n):
        state = gate(state,j,mixer(angle()))
        a,b,t,phase = angle(),angle(),angle(),exp(1j*angle())
        u,w = exp(1j*a)*cos(t),exp(1j*b)*sin(t)
        state = gate(state,j,scale(phase,[[u,w],[-w.conjugate(),u.conjugate()]]))
    for v,length in enumerate(lengths):
        assert abs(sqrt(sum(abs(t)**2 for t in bloch(state,v)))-length) < 1e-13


def fourier_test(g, beta, odd=False):
    n = len(g)
    d = 1 << n
    edges = graph_edges(g)
    L = [row | ((popcount(row)&1) << i) for i,row in enumerate(g)]
    # At pi/4 remove a common phase and use i^cut. The Walsh transform
    # is Gaussian integral before dividing by d.
    cost = [1j**(sum(dot(x,(1 << i)|(1 << j)) for i,j in edges) % 4)
            for x in range(d)]
    sigma = walsh(cost)
    support = [x for x in range(d) if sigma[x]]
    anchor = support[0]
    assert {x ^ anchor for x in support} == span(L)
    assert all((sigma[x]*sigma[x].conjugate())*len(support) == d*d for x in support)
    psi = cost
    for j,t in enumerate(beta):
        psi = gate(psi,j,mixer(t))
    psi = [a/d for a in walsh(psi)]
    assert abs(inner(psi,psi)-1) < 1e-13
    maxima = []
    for i,mask in enumerate(L):
        # P_i = phase X^mask Z_i. Recover its phase from one amplitude,
        # then verify the stabilizer equation at every basis index.
        phase = sign(anchor >> i)*sigma[anchor ^ mask]/sigma[anchor]
        assert phase in (1,-1,1j,-1j)
        assert all(sigma[x ^ mask] == phase*sign(x >> i)*sigma[x] for x in range(d))
        local = {x & mask for x in support}
        f = [exp(-2j*sum(t*sign(x >> j) for j,t in enumerate(beta) if mask & (1 << j)))
             for x in support]
        coeffs = {}
        for b in range(d):
            if b & ~mask:
                continue
            coeff = sum(sign(dot(b,x))*fx for x,fx in zip(support,f))/len(support)
            direct = sum(psi[x ^ mask].conjugate()*phase*sign((x >> i)+dot(x,b))*psi[x]
                         for x in range(d))
            assert abs(direct-coeff) < 1e-13
            # Restrict to the translation group, stripping the affine sign.
            key = linear(L,b)
            shifted = sign(dot(b,anchor))*coeff
            assert abs(coeffs.setdefault(key,shifted)-shifted) < 1e-13
        powers = [abs(z)**2 for z in coeffs.values()]
        assert len(coeffs) == len(local) and abs(sum(powers)-1) < 1e-13
        maxima.append(max(powers))
        assert maxima[-1]+1e-13 >= 1/len(local) >= 2**(-popcount(mask))
        if odd and i == 0:
            assert mask == 15 and local == {x for x in range(16) if dot(x,15)}
            assert len(coeffs) == 8 and linear(L,15) == 0
            assert all(sign(dot(x,15)) == -1 for x in support)
    return maxima


def qaoa_general():
    rnd = samples(859)
    # The center sees vertices 1,2,3. Their six cut edges to 4,5,6
    # make a cycle. Each crossing degree is even but i^6 = -1.
    odd = adjacency(7, [(0,j) for j in (1,2,3)] +
                    [(j,k+3) for j in (1,2,3) for k in (1,2,3) if j != k])
    graphs = [g for n in range(1,5) for g in simple_graphs(n)]
    assert len(graphs) == 75
    for g in graphs+[odd]:
        bloch_test(g,rnd)
        for angles in ([pi*next(rnd) for _ in g], [pi/8]*len(g),
                       [i*pi/4 for i in range(len(g))]):
            maxima = fourier_test(g,angles,g == odd)
        assert all(abs(v-1) < 1e-13 for v in maxima)
    for n in (5,6,7,8):
        for _ in range(4):
            edges = [e for e in combinations(range(n),2) if next(rnd) < .45]
            bloch_test(adjacency(n,edges),rnd)
    for m in range(1,5):
        g = adjacency(2*m,[(2*j,2*j+1) for j in range(m)])
        beta = [s*(.24+.03*j) for j in range(m) for s in (1,-1)]
        assert sum(sin(4*t)**2 for t in beta) > .5*len(beta)
        assert all(abs(v-1) < 1e-13 for v in fourier_test(g,beta))
        for j in range(m):
            u,v = beta[2*j:2*j+2]
            before = [1/sqrt(2),0,0,-1j/sqrt(2)]
            after = [z*exp(-1j*(u*sign(x)+v*sign(x >> 1))) for x,z in enumerate(before)]
            assert after == before
    # Full 1-5 vertex exhaustive restricted Fourier check (1,099 labeled simple
    # graphs x 3 angle assignments = 3,297 instances, Appendix E.5).
    graphs5 = [g for n in range(1, 6) for g in simple_graphs(n)]
    assert len(graphs5) == 1099
    instances5 = 0
    max_disc = 0.0
    for g in graphs5:
        n = len(g)
        d = 1 << n
        edges = graph_edges(g)
        L = [row | ((popcount(row) & 1) << i) for i, row in enumerate(g)]
        cost = [1j**(sum(dot(x, (1 << i) | (1 << j)) for i, j in edges) % 4)
                for x in range(d)]
        sigma = walsh(cost)
        support = [x for x in range(d) if sigma[x]]
        anchor = support[0]
        phases = [sign(anchor >> i) * sigma[anchor ^ mask] / sigma[anchor]
                  for i, mask in enumerate(L)]
        for beta in ([0.0]*n, [((-1)**v)*pi/8 for v in range(n)],
                     [0.12 + 0.17*v for v in range(n)]):
            psi = cost
            for j, t in enumerate(beta):
                psi = gate(psi, j, mixer(t))
            psi = [a / d for a in walsh(psi)]
            for i, mask in enumerate(L):
                phase = phases[i]
                f = [exp(-2j*sum(t*sign(x >> j) for j, t in enumerate(beta) if mask & (1 << j)))
                     for x in support]
                for b in range(d):
                    if b & ~mask:
                        continue
                    coeff = sum(sign(dot(b, x))*fx for x, fx in zip(support, f)) / len(support)
                    direct = sum(psi[x ^ mask].conjugate()*phase*sign((x >> i)+dot(x, b))*psi[x]
                                 for x in range(d))
                    disc = abs(abs(direct)**2 - abs(coeff)**2)
                    if disc > max_disc:
                        max_disc = disc
                    assert abs(direct - coeff) < 1e-13
            instances5 += 1
    assert instances5 == 3297 and max_disc < 1e-14
    print("    1099 graphs (n<=5) x 3 angle sets = %d instances, max |disc| = %.3e" %
          (instances5, max_disc))
    singlet_path()


def singlet_path():
    # Six-site path, center 2,3 and singlet on 1,4.
    # Sum amplitudes coherently, including both exterior spins.
    for beta,gamma in product((0,.13,.48,1.2),(.17,.39,.71,1.04)):
        R = [[cos(beta),-1j*sin(beta)],[-1j*sin(beta),cos(beta)]]
        g = cos(2*gamma)
        a = exp(-1j*gamma)
        b = exp(1j*gamma)*g
        center = [sum(R[i][x]*R[j][y]*(a if x==y else b)/2
                      for x,y in product(range(2),repeat=2))
                  for i,j in product(range(2),repeat=2)]
        norm = sum(abs(t)**2 for t in center)
        assert abs(norm-(1+g*g)/2)<1e-12
        assert abs(sum(t.conjugate()*center[i^2] for i,t in enumerate(center))
                   /norm-2*g*g/(1+g*g))<1e-12
        projected = [0j]*64
        for u in range(64):
            z = [(-1)**((u>>i)&1) for i in range(6)]
            projected[u] = exp(-1j*gamma*sum(x*y for x,y in zip(z,z[1:])))/8
        for j in range(6):
            projected = [R[(u>>j)&1][0]*projected[u&~(1<<j)]+
                         R[(u>>j)&1][1]*projected[u|(1<<j)] for u in range(64)]
        total = 0
        for outside in (0,1,32,33):
            vec = []
            for x,y in product(range(2),repeat=2):
                u = outside+(x<<2)+(y<<3)
                vec.append((projected[u+16]-projected[u+2])/sqrt(2))
            vec = [(vec[i]+vec[3-i])/2 for i in range(4)]
            prob = sum(abs(t)**2 for t in vec)
            total += prob
            assert abs(abs(sum(x.conjugate()*y for x,y in zip(center,vec)))**2
                       -norm*prob)<1e-12
        assert abs(total-norm*(1-g*g)/4)<1e-12


def multiply(a,b):
    phase = a[0]*b[0]
    word = ""
    for x,y in zip(a[1],b[1]):
        if x=="I" or y=="I" or x==y:
            word += y if x=="I" else x if y=="I" else "I"
        else:
            phase *= 1j if x+y in ("XY","YZ","ZX") else -1j
            word += next(z for z in "XYZ" if z!=x and z!=y)
    return phase,word

def polymul(*polys):
    result = [1]
    for poly in polys:
        acc = [0]*(len(result)+len(poly)-1)
        for i,x in enumerate(result):
            for j,y in enumerate(poly):
                acc[i+j] += x*y
        result = acc
    return result


def synthesis_enumerators():
    # Outward-interval verification of Proposition 2(1) adaptive CCZ T-count slope:
    # max_{P != I} |<CCZ|P|CCZ>| = 1/2 across all 63 non-identity 3-qubit Paulis,
    # and log_2(16/9) / log_2(sec^2(pi/8)) = log_2(16/9) / log_2(4 - 2*sqrt(2)) = 3.633560... > 3.63356.
    ccz_vec = [1]*7 + [-1]
    assert max(abs(numerator(ccz_vec, k)) for k in range(1, 64)) == 4  # 4/8 = 1/2
    slope_ccz = lg(F(16, 9)) / lg(4 - 2*root(2))
    slope_ccz.prefix("3.633560")
    for n in range(1,13):
        for x in range(1<<n):
            b = x&1
            w = popcount((x>>1)^(((1<<(n-1))-1)*b))
            digits = range((n-1).bit_length())
            signed = (n-sum(1<<j for j in digits))*(-1)**b
            signed += sum((1<<j)*(-1)**(b^((w>>j)&1)) for j in digits)
            assert signed==n-2*popcount(x)
    for n in (5,7):
        if n==5:
            a = "XZZXI"
            gens = [a[i:]+a[:i] for i in range(4)]
        else:
            gens = ["".join(p if x&(1<<i) else "I" for x in range(1,8))
                    for p in "XZ" for i in range(3)]
        group = [(1,"I"*n)]
        for g in gens:
            group += [multiply(v,(1,g)) for v in group]
        assert len(set(group))==2**(n-1)
        if n==5:
            words = {s[i:]+s[:i] for s in ("XZZXI","XYIYX","IZYYZ")
                     for i in range(5)}
            assert set(group) == {(1,x) for x in words|{"IIIII"}}
        seen = set()
        polynomials = {}
        # Note (Steane n=7): logical Y_bar = i X_bar Z_bar = -Y^{\otimes 7}.
        # The real input state in Appendix G.2 has identically zero Y expectation,
        # so the Y coset drops out identically and the Steane recursion is unaffected.
        for logical in "IXYZ":
            full, counts = Counter(), Counter()
            for g in group:
                sign,word = multiply((1,logical*n),g)
                assert sign in (1,-1) and word not in seen
                assert (sign,word) == multiply(g,(1,logical*n))
                seen.add(word)
                key = (n-word.count("I"),int(sign.real))
                full[key] += 1
                if n == 5 or "Y" not in word:
                    counts[key] += 1
            if n == 7:
                target = ({(0,1):1,(4,1):21,(6,-1):42} if logical == "I" else
                          {(3,1):7,(5,-1):42,(7,1):15})
                assert full == target
                target = ({(0,1):1,(4,1):14} if logical == "I" else
                          {} if logical == "Y" else {(3,1):7,(7,1):8})
            else:
                target = ({(0,1):1,(4,1):15} if logical == "I" else
                          {(3,-1):10,(5,1):6})
            assert counts == target
            polynomials[logical] = [counts[i,1]-counts[i,-1] for i in range(n+1)]
        assert len(seen) == 4*2**(n-1)
        D, N = polynomials["I"], polynomials["X"]
        assert D[-1] == 0
        diff = [(1 if n == 7 else -1)*x-y for x,y in zip(N,[0]+D)]
        if n == 7:
            assert diff == polymul([0,8],[-F(1,4),0,1],[-F(1,2),0,1],[-1,0,1])
        else:
            assert diff == polymul([0,1],[1,0,-3],[-1,0,7])


def noise():
    # P,Q below are probabilities of one ordered word. Words of the
    # same weight have the same mass, with multiplicity binom(m,j).
    for N in range(2,19):
        for m in range(1,N//2+1):
            for k in range(N+1):
                q = F(k,N)
                kl, tv = box(0), F(0)
                mass = 0
                for j in range(m+1):
                    mult = comb(m,j)
                    P = F(comb(k,j)*comb(N-k,m-j),comb(N,m)*mult)
                    Q = q**j*(1-q)**(m-j)
                    assert P == F(prod(range(k-j+1,k+1))*prod(range(N-k-m+j+1,N-k+1)),
                                  prod(range(N-m+1,N+1)))
                    mass += mult*P
                    tv += mult*abs(P-Q)/2
                    if P and P != Q:
                        assert Q > 0
                        kl += mult*P*lg(P/Q)*LN2
                bound = F(m*(m-1),2*(N-1)*(N-m+1))
                chain = sum(F(i,(N-1)*(N-i)) for i in range(m))
                assert mass == 1 and 2*tv**2*S <= kl.l <= kl.h <= chain*S <= bound*S
    # p=1/2 output dephasing discards the entire T-state coherence.
    alpha = 1-F(1,2**40)
    h = -alpha*lg(alpha)-(1-alpha)*lg(1-alpha)
    assert h.h*2**26 < S
    ket = [1/sqrt(2),exp(1j*pi/4)/sqrt(2)]
    for i,j in product(range(2),repeat=2):
        element = ket[i]*ket[j].conjugate()*(1+sign(i+j))/2
        assert abs(element-int(i==j)/2) < 1e-14


if __name__ == "__main__":
    checks = (witness_6to4, old_witness_cap, moments, grid, distill, rank_extent,
              w_counterexample, octahedron_bootstrap, distill_nogo_small,
              paired_rounding, contractions_renyi, symplectic, phases,
              qaoa_general, synthesis_enumerators, noise)
    assert len(set(checks)) == 16
    for check in checks:
        check()
        print("PASS", check.__name__, flush=True)
    print("%d/16 PASS" % len(checks))
