"""Derive the homogeneous equal-mass banana operators from the Bessel equation."""
from math import comb

import sympy as sp

z, t, H, r, s = sp.symbols('z t H rho s')


def bessel_power(n):
    """Normal order x^k P_k(H), with H=x d/dx and H^2 f=x f."""
    prev, curr = {}, {0: sp.Integer(1)}
    for j in range(n+1):
        nxt = {k: (H+k)*v for k, v in curr.items()}
        for k, v in prev.items():
            nxt[k+1] = nxt.get(k+1, 0) - j*(n+1-j)*v
        prev, curr = curr, {k: sp.expand(v) for k, v in nxt.items()}
    return curr


def pf(loop):
    """Remove the left factor H^2 after multiplying series coefficient m by (m!)^2."""
    out = []
    for k, v in sorted(bessel_power(loop+1).items()):
        assert k == len(out)
        numerator = v*sp.rf(H+1, k)**2
        q, rem = sp.div(numerator, (H+k)**2, H)
        assert rem == 0
        out.append(sp.factor(q))
    return out


def ordinary(terms, variable, at_t=False):
    """Convert Euler polynomials into primitive ordinary derivative coefficients."""
    L = sp.degree(terms[0], H)
    euler = sum(variable**k*v for k, v in enumerate(terms))
    if at_t:  # g(t)=F(1/t)/t
        euler = sp.cancel(variable**(len(terms)-1) *
                          euler.subs({variable: 1/variable, H: -H-1}))
    p = sp.Poly(euler, H)
    assert p.degree() == L
    # Stirling numbers for (x d/dx)^m.
    row = [1] + [0]*L
    coeff = [0]*(L+1)
    for m in range(L+1):
        for j in range(m+1):
            coeff[j] += p.nth(m)*row[j]*variable**j
        row = [0] + [j*row[j]+row[j-1] for j in range(1, L+1)]
    common = sp.gcd_list([sp.expand(c) for c in coeff])
    return [sp.factor(sp.cancel(c/common)) for c in coeff]


def indicial(coeff, x, point):
    """Check Fuchs bounds and return the monic indicial polynomial."""
    weights = {}
    for j, c in enumerate(coeff):
        if c == 0:
            continue
        v, a = sp.Poly(c.subs(x, s+point), s).terms()[-1]
        weights[j] = v[0]-j, a
    shift = min(i for i, _ in weights.values())
    assert weights[len(coeff)-1][0] == shift
    poly = sum(a*sp.ff(r, j) for j, (i, a) in weights.items() if i == shift)
    return sp.factor(sp.Poly(poly, r).monic().as_expr())


def constant_terms(n, bound):
    row = [1] + [0]*bound
    for _ in range(n):
        row = [sum(comb(i, j)**2*row[j] for j in range(i+1))
               for i in range(bound+1)]
    return row


def verify(L):
    n = L+1
    terms = pf(L)
    assert terms[0] == H**L
    sample = constant_terms(n, 60)
    for m in range(len(sample)):
        assert sum(v.subs(H, m-k)*sample[m-k]
                   for k, v in enumerate(terms) if k <= m) == 0
    dz, dt = ordinary(terms, z), ordinary(terms, t, True)
    assert len(dt) == len(dz) == L+1
    levels = [j*j for j in range(n, 0, -2)]
    for coeff, var, points in ((dt, t, levels), (dz, z, [sp.Rational(1, u) for u in levels])):
        roots = sp.roots(coeff[-1], var)
        assert set(roots) == {0, *points}
        assert sum(roots.values()) == sp.degree(coeff[-1], var)
        assert all(roots[u] == 1 for u in points)
        for point in points:
            expected = sp.ff(r, L-1)*(r-sp.Rational(L-2, 2))
            assert sp.expand(indicial(coeff, var, point)-expected) == 0
    assert indicial(dz, z, 0) == r**L
    threshold = indicial(dt, t, n*n)
    at_zero = indicial(dt, t, 0)
    assert sp.degree(sp.gcd(at_zero, at_zero.diff(r)), r) > 0
    print(f"L={L}   n={n}   H=z*d/dz")
    for k, v in enumerate(terms):
        print(f"  P_{k}(H) = {v}")
    print("  leading in z =", dz[-1])
    print("  leading in t =", dt[-1])
    print("  finite t =", [0]+levels[::-1], "  plus infinity")
    print("  I(z=0) =", indicial(dz, z, 0))
    print("  I(t=0) =", at_zero)
    print(f"  I(t={n*n}) =", threshold)
    print()
    return dt


if __name__ == '__main__':
    for loop in range(2, 8):
        verify(loop)
