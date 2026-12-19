"""Check numerical ingredients of the two-Frobenius GSp4 certificate (Theorem 5.6)."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import factorial

import numpy as np
import sympy as sp

from frobenius import compute, field, save


def cycles(perm):
    seen = set()
    count = 0
    for i in perm:
        if i not in seen:
            count += 1
            while i not in seen:
                seen.add(i)
                i = perm[i]
    return count


def sign_euler(n):
    chi = {1: 0, 2: 2}
    for m in range(3, n+1):
        chi[m] = -2*(-1)**(m-3) - 2*chi[m-1]
    freq = Counter(map(cycles, permutations(range(n))))
    e = sum(v*(-1)**(n-k)*chi[k] for k, v in freq.items())
    assert e == (-1)**(n-2)*(n-1)*factorial(n)
    print(f"S_{n}: chi by cycle count {chi}, sign Euler {e//factorial(n)}")


def verify_transform():
    q, k, h = sp.symbols("q K h")
    poly = sp.series(1/(1+k*h+q*h*h), h, 0, 6).removeO().coeff(h, 5)
    assert poly == -k**5+4*q*k**3-3*q*q*k
    corr = (1-q-poly.subs(k, q-1))-2*(1-poly.subs(k, -1))
    assert sp.expand(corr-q*q*(q**3-9*q**2+25*q-19)) == 0
    print("Inverse Fourier correction =", sp.cancel(corr/q**2))


def resultant(f, g, p):
    """Finite-field resultant, coefficient arrays in descending order."""
    m, n = len(f)-1, len(g)-1
    if n == 0:
        return pow(g[0], m, p)
    r = f.copy()
    inv = pow(g[0], -1, p)
    while len(r) >= len(g):
        if r[0]:
            c = r[0]*inv % p
            for j, a in enumerate(g):
                r[j] = (r[j]-c*a) % p
        r.pop(0)
    while r and not r[0]:
        r.pop(0)
    if not r:
        return 0
    scale = (-1)**(m*n) * pow(g[0], m-len(r)+1, p)
    return scale * resultant(g, r, p) % p


def direct_sign_trace(p, t):
    """Minus the quadratic character sum of quintic discriminants."""
    total = 0
    for a, b, c in product(range(p), range(p), range(1, p)):
        f = [1, p-1, a, b, -t*c % p, c]
        df = [(5-i)*v % p for i, v in enumerate(f[:-1])]
        val = pow(resultant(f, df, p), (p-1)//2, p)
        total -= -1 if val == p-1 else val
    return total


def extension_cross_check(p, t):
    """Independent count over F_(p^2) without quotienting pair states by scaling.

    Form a table for ordered pairs by literal enumeration, translate it by
    each possible third element, then count complementary pairs and triples.
    """
    q = p*p
    sub, _, inv = field(p, 2)
    add = sub[:, sub[0]]
    s = add[1:, 1:]
    r = add[inv[1:, None], inv[1:]]
    pairs = np.bincount((q*s+r).ravel(), minlength=q*q).reshape(q, q)
    triples = np.zeros_like(pairs)
    for x in range(1, q):
        triples += pairs[np.ix_(sub[:, x], sub[:, inv[x]])]
    assert triples.sum() == (q-1)**3
    other = pairs[np.ix_(sub[1], sub[t % p])]
    return int(triples[1, t % p]), int((triples*other).sum())


def valuation(a, p):
    assert a != 0
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    return v


def nonsquare_2(a):
    v = valuation(a, 2)
    unit = a//2**v % 8
    print(f"v2({a})={v}, odd unit mod 8 = {unit}")
    return v % 2 == 1 or unit != 1


def newton(poly, p):
    """Root valuations via the lower convex hull of (degree, valuation)."""
    hull = []
    slopes = []
    for i, a in enumerate(reversed(poly)):
        if a == 0:
            continue
        v = valuation(a, p)
        while hull:
            j, w = hull[-1]
            s = Fraction(v-w, i-j)
            if not slopes or slopes[-1] < s:
                slopes.append(s)
                break
            slopes.pop()
            hull.pop()
        hull.append((i, v))
    return sorted(-s for k, s in enumerate(slopes)
                  for _ in range(hull[k+1][0]-hull[k][0]))


def certify(rows):
    polys = {}
    for t, p, _, _, n5_2, n3_2, a, a2, b, _, c1, c0 in rows:
        if t != 27 or p not in (7, 19):
            continue
        assert (n3_2, n5_2) == extension_cross_check(p, t)
        assert a == direct_sign_trace(p, t)
        assert a2 == a*a-2*b
        polys[p] = [1, -a, b, c1, c0]
        print(f"t=27, p={p}: {polys[p]}, discriminant sum and extension counts checked")
        print("Root valuations:", list(map(str, newton(polys[p], p))))
    assert newton(polys[7], 7) == [0, Fraction(3, 2), Fraction(3, 2), 3]
    assert newton(polys[19], 19) == [0, 1, 2, 3]
    # For Y=X+r/X first test Q_2(Y)/Q_2, then X over this quadratic field.
    _, c3, b, _, _ = polys[7]
    r = 7**3
    assert nonsquare_2(c3*c3-4*(b-2*r))
    assert nonsquare_2((b+2*r)**2-4*r*c3*c3)
    X = sp.Symbol("X")
    f = sp.Poly.from_list(polys[19], gens=X)
    u, v = int(f.eval(5)), int(f.diff().eval(5))
    assert valuation(u, 2) > 2*valuation(v, 2)
    print(f"p=19: f(5)={u}, f'(5)={v}, v2 = {valuation(u, 2)}, {valuation(v, 2)}")
    print("Dyadic irreducibility, Hensel and slope checks passed.")


if __name__ == "__main__":
    for n in [4, 5]:
        sign_euler(n)
    verify_transform()
    data = list(compute())
    save(data)
    certify(data)
