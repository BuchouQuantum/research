"""Elementary exact tests for X^4-aX^3+bX^2-arX+r^2, r=p^3."""
from math import isqrt
from functools import cache


def square(n):
    return n >= 0 and isqrt(n)**2 == n


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def square2(n):
    if not n:
        return True
    v = valuation(n)
    return v % 2 == 0 and (n >> v) % 8 == 1


def sqrt2mod(n, k):
    """One square root in Z_2 modulo 2^k. Choose odd unit root 1 mod 4."""
    assert n and square2(n)
    v = valuation(n)//2
    u, x = n >> (2*v), 1
    for i in range(3, k+1):
        if ((x*x-u) >> i) & 1:
            x += 1 << (i-1)
    assert (x*x-u) % (1 << (k+1)) == 0
    return x << v


def split_squares(c, d):
    """Whether either c +/- sqrt(d) is square over Q2, for square d.
    For nonzero product the valuations are each at most v2(product).
    """
    if not d:
        return [square2(c)]*2
    if c*c == d:
        return [True, square2(2*c)]
    k = valuation(c*c-d)+3
    s = sqrt2mod(d, k)
    assert (c+s)*(c-s) % (1 << k) == (c*c-d) % (1 << k)
    return [square2(c+s), square2(c-s)]


def local_result(a, C, D, N):
    # u=(a+sqrt(D))/2, 4*(u^2-4r)=2C+2*a*sqrt(D).
    # If D nonsquare, 2C+2a sqrt(D)=(x+y sqrt(D))^2 implies
    # x^2=C +/- 2 sqrt(N) and xy=a. Conversely these suffice.
    if square2(D):
        flags = split_squares(2*C, 4*a*a*D)
        return False, any(flags), "D square", flags
    if not square2(N):
        return True, False, "nonsquare norm", []
    if not a:
        flags = [square2(2*C), square2(2*C*D)]
    else:
        flags = split_squares(C, 4*N)
    return not any(flags), False, "square norm, extension test", flags


def galois(a, r, D, N):
    """Splitting-field group over Q, using the Weil inequalities."""
    if square(D):
        e = isqrt(D)
        d1, d2 = ((a+e)**2-16*r, (a-e)**2-16*r)
        rank = int(not square(d1)) + int(not square(d2))
        if rank == 2 and square(d1*d2):
            rank = 1
        return False, ["trivial", "C2", "V4"][rank]
    if not N:
        return False, "C2"  # (X^2-r)^2
    # Both real conjugates of u^2-4r are negative.
    if square(N):
        return True, "V4"
    if square(D*N):
        return True, "C4"
    return True, "D8"


def factor_witness(a, b, r, candidates):
    """Multivariate strong Hensel criterion for the two coefficient errors."""
    for c, d in candidates:
        e, f = -a-c, b-d+c*(a+c)
        u, v = c*f+d*e+a*r, d*f-r*r
        jac = (f-d+c*(a+2*c))*(f-d)+d*(a+2*c)**2
        if jac and not (u % (2 << (2*valuation(jac))) or
                        v % (2 << (2*valuation(jac)))):
            return dict(c=c, d=d, errors=[u, v], jacobian=jac, v_J=valuation(jac))


def lifts(a, b, r, irreducible, has_root):
    """All monic linear/quadratic divisors mod 2^k, including singular lifts.
    For quadratics X^2+cX+d determine the monic quotient uniquely from
    the two highest nonleading terms. Check the two remaining coefficients.
    """
    roots, quads = [0], [(0, 0)]
    counts = []
    k = 0
    need_factor = (not (irreducible or has_root) and a*a-4*b+8*r != 0
                   and (b+2*r)**2 != 4*r*a*a)
    factor = None
    while (k < 12 or (irreducible and quads) or (not has_root and roots)
           or (need_factor and not factor)):
        h = 1 << k
        mask = 2*h-1
        roots = [x for y in roots for x in (y, y+h)
                 if (((x-a)*x+b)*x*x-a*r*x+r*r) & mask == 0]
        new = []
        for u, v in quads:
            for c in (u, u+h):
                e = -a-c
                for d in (v, v+h):
                    f = b-d-c*e
                    if (c*f+d*e+a*r) & mask == 0 and (d*f-r*r) & mask == 0:
                        new.append((c, d))
        quads = new
        k += 1
        counts.append([len(roots), len(quads)])
        if k == 12:
            examples = [roots[:1], quads[:1]]
        if need_factor and not factor and k >= 12:
            assert quads
            factor = factor_witness(a, b, r, quads)
    assert bool(roots) == has_root
    assert bool(roots or quads) != irreducible
    return dict(counts=counts, examples12=examples, factor_witness=factor,
                obstruction_at_12=counts[11] == [0, 0],
                first_empty=next((j for j, c in enumerate(counts, 1) if c == [0, 0]), None))


def simple_root(a, b, r):
    """Find an explicit strong Hensel witness for a simple rational 2-adic root."""
    roots = [0]
    h = 1
    while roots:
        new = []
        for y in roots:
            for x in (y, y+h):
                f = (((x-a)*x+b)*x-a*r)*x+r*r
                g = ((4*x-3*a)*x+2*b)*x-a*r
                if g and f and valuation(f) > 2*valuation(g):
                    return dict(x=x, f=f, df=g, v_f=valuation(f), v_df=valuation(g))
                if not f % (2*h):
                    new.append(x)
        roots, h = new, 2*h
    raise ArithmeticError("missing simple root")


@cache
def invariants(p, a, b):
    r = p**3
    D, C, N = a*a-4*b+8*r, a*a-2*b-4*r, (b+2*r)**2-4*r*a*a
    assert C*C-a*a*D == 4*N
    # (|a|+sqrt(D))^2 <= 16r.
    gap = 16*r-a*a-D
    assert D >= 0 and gap >= 0 and gap*gap >= 4*a*a*D
    assert b % p == 0
    irr, lin, reason, flags = local_result(a, C, D, N)
    iq, gal = galois(a, r, D, N)
    assert not irr or iq
    lift = lifts(a, b, r, irr, lin)
    root = simple_root(a, b, r) if lin and D*N else None
    return dict(p=p, a=a, b=b, P=[1, -a, b, -a*r, r*r], D=D, N=N, C=C,
                Weil=True, Mazur=True, Q_irreducible=iq, Galois=gal,
                D_sq2=square2(D), N_sq2=square2(N), Q2_irreducible=irr,
                Q2_has_root=lin, Q2_test=reason, square_flags=flags,
                lifts=lift, strong_Hensel=root)
