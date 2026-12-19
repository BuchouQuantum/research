"""Independent check of the three-loop positive cut via two elliptic periods."""
import math

import mpmath as mp
import sympy as sp

from coarea import cube, integrate
from picard_fuchs import ordinary, pf


def check_change_of_variable():
    # w(x)=(1-y)W(y) for y=x/(x-1).  The negative real axis maps to (0,1).
    x, y = sp.symbols("x y")
    b0, b1, b2 = ordinary(pf(2), x, True)
    W = sp.Function("W")(y)
    w = (1-y)*W
    X = y/(y-1)
    dy = 1/X.diff(y)
    first = dy*w.diff(y)
    lhs = b2*dy*first.diff(y)+b1*first+b0*w
    rhs = (y-1)*(y*(y-1)*(8*y-9)*W.diff(y, 2)
                 + (24*y*y-34*y+9)*W.diff(y) + (8*y-6)*W)
    assert sp.cancel(lhs.subs(x, X) - rhs) == 0


def normalized_period(x, terms):
    y = x/(x-1)
    assert 0 < y < 1
    prev, curr = mp.mpf(0), mp.mpf(1)
    value, power = curr, mp.mpf(1)
    for n in range(1, terms):
        prev, curr = curr, ((17*n*(n-1)+6)*curr-8*(n-1)**2*prev)/(9*n*n)
        power *= y
        value += power*curr
    return (1-y)*value


def cut(t, terms):
    x = (10-t+mp.sqrt((t-4)*(t-16)))/2
    conjugate = 9/x
    return 4*mp.pi**2/9*(x*normalized_period(x, terms)**2
                         - conjugate*normalized_period(conjugate, terms)**2)


def run():
    check_change_of_variable()
    rule = cube(3, 72)
    with mp.workdps(65):
        for t in (17, 19, 23, 31):
            area, _ = integrate(3, math.log(t), rule)
            val = cut(t, 3000)
            assert abs(val-cut(t, 2000)) < mp.mpf("1e-37")
            assert abs(val-area) < 1e-12
            print(f"t={t}, elliptic={mp.nstr(val, 30)}, coarea={area:.15g}")


if __name__ == "__main__":
    run()
