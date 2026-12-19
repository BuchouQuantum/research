"""Exact Picard-Fuchs pullback, quartic reduction, and j over the double cover."""
from math import isqrt

from sympy import (Poly, cancel, diff, discriminant, factor, fraction,
                   multiplicity, primerange, rem, symbols)

from picard_fuchs import ordinary, pf, t

x, u = symbols('x u')
T = 10-x-9/x


def zero(expr):
    assert cancel(expr) == 0


def square_root_equation():
    a0, a1, a2, a3 = ordinary(pf(3), t, True)
    P = factor(a2/(3*a3))
    Q = factor((a1/a3-diff(P, t)-2*P**2)/4)
    zero(a0/a3 - 2*diff(Q, t) - 4*P*Q)
    print("Monic D_t^2+P D_t+Q:", P, Q)
    # y(T(x)) = sqrt(x) * v(x), so the symmetric square has gauge x.
    p = factor(P.subs(t, T)*diff(T, x) - diff(T, x, 2)/diff(T, x))
    q = factor(Q.subs(t, T)*diff(T, x)**2)
    b0, b1, b2 = ordinary(pf(2), x, True)
    zero(p+1/x-b1/b2)
    zero(q+p/(2*x)-1/(4*x*x)-b0/b2)
    print("Pullback t =", T, "; symmetric square gauge x")
    print("Elliptic D_x coefficients (ascending):", b0, b1, b2)
    return b0, b1, b2


def elliptic_j(ode):
    # Discriminant in v of (u+v+1)(uv+u+v)-xuv.
    v = symbols("v")
    F = discriminant((u+v+1)*(u*v+u+v)-x*u*v, v)
    b0, b1, b2 = ode
    # L_2(du/sqrt(F)) = d_u(R/F^(3/2)) du, after clearing 4 F^(5/2).
    R = u*(u-1)*(u+1)*((3-x)*(u*u+1)+(x*x+3)*u)
    zero(4*b0*F**2 - 2*b1*F*diff(F, x)
         + b2*(3*diff(F, x)**2-2*F*diff(F, x, 2))
         - 4*F*diff(R, u) + 6*R*diff(F, u))
    a, b, c, d, e = Poly(F, u).all_coeffs()
    I = 12*a*e - 3*b*d + c*c
    K = 72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3
    zero(4*I**3-K**2-27*discriminant(F, u))
    j = factor(6912*I**3/(4*I**3-K**2))
    conjugate = factor(j.subs(x, 9/x))
    # Classical X_0(3) parametrization.
    h = 729*(x-1)/(x*x*(x-9))
    zero(j-(h+27)*(h+243)**3/h**3)
    zero(conjugate-(h+27)*(h+3)**3/h)
    zero(h.subs(x, 9/x)-729/h)
    print("quartic =", F)
    print("j(x) =", j)
    print("j(9/x) =", conjugate)
    return j, conjugate


def descend(expr):
    """Reduce numerator and denominator modulo x^2+(t-10)x+9."""
    A, B = fraction(cancel(expr))
    cover = x*x+(t-10)*x+9
    value = factor(rem(A, cover, x)/rem(B, cover, x))
    assert x not in value.free_symbols
    zero(expr-value.subs(t, T))
    return value


def prime_examples(j, conjugate):
    S, N = descend(j+conjugate), descend(j*conjugate)
    disc = factor(S*S-4*N)
    assert factor(j-conjugate) != 0
    square = (t-8)*(t-4)*(t+2)*(t*t-4*t+8)*(t**3-12*t*t-16*t-64)/t**3
    zero(disc-(t-4)*(t-16)*square**2)
    print("Tr =", S)
    print("Nm =", N)
    print("Discriminant =", disc)
    print("Quadratic equation: J^2-Tr*J+Nm=0")
    for C, power in [(S, 3), (N, 4)]:
        A, B = fraction(C)
        assert B == t**power and Poly(A, t).domain.is_ZZ
        k = abs(int(A.subs(t, 0)))
        assert k and k & (k-1) == 0
    print("p, cover discriminant, den(Tr), den(Nm), negative j valuations")
    for p in primerange(17, 64):
        D = (p-4)*(p-16)
        assert D % p == pow(8, 2, p)
        assert isqrt(D)**2 != D
        ds = S.subs(t, p).q
        dn = N.subs(t, p).q
        assert (ds, dn) == (p**3, p**4)
        v_sum, v_product = -multiplicity(p, ds), -multiplicity(p, dn)
        assert 2*v_sum < v_product
        valuations = (v_sum, v_product-v_sum)
        print(p, D, ds, dn, valuations)


if __name__ == "__main__":
    prime_examples(*elliptic_j(square_root_equation()))
