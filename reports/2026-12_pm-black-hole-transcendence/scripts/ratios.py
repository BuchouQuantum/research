"""Exact ratio resultants and cyclotomic factor certificates in Z[T].
Polynomials are stored highest coefficient first.
"""
from functools import cache
from math import gcd
import sympy as sp

T, Y = sp.symbols("T Y")


def orders(bound):
    # If phi(n)|bound then l-1|bound for every prime l|n.
    # Here bound is a power of 2, so all odd primes have exponent one.
    assert bound in (8, 64)
    odd = [p for p in range(3, bound+2, 2) if bound % (p-1) == 0 and sp.isprime(p)]
    vals = [1]
    for p in odd:
        vals += [p*v for v in vals]
    return sorted(n for v in vals for e in range(bound.bit_length()+1)
                  if bound % int(sp.totient(n := v << e)) == 0)


ORDERS = {d: orders(d) for d in (8, 64)}
assert ORDERS[8] == [1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 16, 20, 24, 30]
assert len(ORDERS[64]) == 35
PHI = {n: tuple(map(int, sp.cyclotomic_poly(n, T, polys=True).all_coeffs()))
       for n in ORDERS[64]}


def remainder(poly, divisor):
    """Integer remainder by a monic divisor."""
    assert divisor[0] == 1
    r = list(poly)
    for i in range(len(poly)-len(divisor)+1):
        if r[i]:
            c = r[i]
            for j, d in enumerate(divisor):
                r[i+j] -= c*d
    return r[1-len(divisor):]


def hits(poly, bound):
    # Phi_n irreducible over Q, so the only other possible monic gcd is Phi_n.
    return [n for n in ORDERS[bound] if not any(remainder(poly, PHI[n]))]


def power_sums(f, count):
    s = [4]
    for k in range(1, count+1):
        z = k*f[k] if k <= 4 else 0
        s.append(-z-sum(f[i]*s[k-i] for i in range(1, min(k, 5))))
    return s


@cache
def resultant(f, g, r):
    """Res_Y(g(Y),f(TY)). Newton sums of r*alpha/beta are s_k(f)s_k(g)
    since Y -> r/Y permutes the roots of g. Scale back by substituting rT.
    """
    assert f[4] == g[4] == r*r
    assert f[3] == r*f[1] and g[3] == r*g[1]
    u, v = power_sums(f, 16), power_sums(g, 16)
    c = [1]
    for i in range(1, 17):
        s = -sum(c[i-j]*u[j]*v[j] for j in range(1, i+1))
        assert s % i == 0
        c.append(s//i)
    ans = []
    for i, b in enumerate(c):
        z, rem = divmod(b*r**8, r**i)
        assert rem == 0
        ans.append(z)
    assert ans[0] == ans[-1] == r**8 and ans == ans[::-1]
    return tuple(ans)


def sympy_check(f, g, res):
    """Independent elimination over ZZ[T] for the published comparisons."""
    fy = sp.Poly.from_list(f, gens=Y, domain=sp.ZZ).as_expr()
    gy = sp.Poly.from_list(g, gens=Y, domain=sp.ZZ).as_expr()
    elim = sp.Poly(sp.resultant(gy, fy.subs(Y, T*Y), Y), T, domain=sp.ZZ)
    assert list(map(int, elim.all_coeffs())) == list(res)
    for n in ORDERS[64]:
        assert elim.gcd(sp.Poly.from_list(PHI[n], gens=T, domain=sp.ZZ)).is_one


@cache
def internal(f, r):
    all_ratios = resultant(f, f, r)
    # Remove precisely the four labelled diagonal terms, even if roots repeat.
    diag = [1, -4, 6, -4, 1]
    z = list(all_ratios)
    for i in range(13):
        for j in range(1, 5):
            z[i+j] -= diag[j]*z[i]
    assert not any(z[13:])
    off = z[:13]
    a, b = -f[1], f[2]
    # f(X)f(-X) at X^2=rT.
    squares = [r**4, (2*b-a*a)*r**3, (b*b+2*r*r-2*a*a*r)*r**2,
               (2*b-a*a)*r**3, r**4]
    h, k = hits(off, 8), hits(squares, 8)
    assert set(k).issubset(h)
    return dict(ratios_ij_hits=h, alpha_squared_over_r_hits=k,
                power_regular=not h, off_diagonal=off, squares=squares)


def separation(left, right, independent=False):
    assert left["p"] == right["p"]
    r = left["p"]**3
    f, g = tuple(left["P"]), tuple(right["P"])
    res = resultant(f, g, r)
    bad = hits(res, 64)
    if independent:
        sympy_check(f, g, res)
    return dict(p=left["p"], left_P=f, right_P=g, resultant=res,
                content=gcd(*res), cyclotomic_hits=bad,
                all_35_gcd_one=not bad, sympy_cross_check=independent)
