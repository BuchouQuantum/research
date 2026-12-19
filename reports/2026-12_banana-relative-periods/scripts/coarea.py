"""Coarea quadrature in log coordinates, using the minimum and maximum as endpoints."""
import itertools
import math

import numpy as np
from numpy.polynomial.legendre import leggauss


def cube(loop, order):
    """Compress a product Gauss rule using permutations of the interior points."""
    z, w = leggauss(order)
    d = loop-1
    indices = np.array(list(itertools.combinations_with_replacement(range(order), d)))
    mult = np.full(len(indices), math.factorial(d), dtype=int)
    for j in range(1, d):
        mult //= 1+(indices[:, :j] == indices[:, j, None]).sum(axis=1)
    weights = mult*(w[indices]/2).prod(axis=1)
    assert abs(weights.sum()-1) < 2e-14
    return (z[indices]+1)/2, weights


def value_derivative(R, y):
    """Return log(Phi) and its radial derivative without large exponentials."""
    e = np.exp(-R)
    s = 1+e
    a = 1+e
    ds = -e
    da = -e
    for v in y.T:
        left, right = np.exp(-R*v), np.exp(-R*(1-v))
        s, ds = s+left, ds-v*left
        a, da = a+right, da-(1-v)*right
    return R+np.log(s*a), 1+ds/s+da/a


def integrate(loop, log_t, rule):
    """Newton from the upper bound R=log(t) for a convex radial log(Phi)."""
    assert log_t > 2*math.log(loop+1)
    y, weights = rule
    R = np.full(len(weights), float(log_t))
    for _ in range(40):
        h, derivative = value_derivative(R, y)
        error = h-log_t
        if np.max(np.abs(error)) < 2e-15*max(1, log_t):
            break
        R -= error/derivative
    else:
        raise ArithmeticError("Newton iteration did not converge")
    assert np.all((R > 0) & (derivative > 0))
    ratio = np.sum(weights*(R/log_t)**(loop-1)/derivative)
    area = loop*(loop+1)*math.exp(-log_t)*log_t**(loop-1)*ratio
    assert area > 0
    return area, ratio


def run():
    print("L,t,log_t,A,ratio,abs_delta_ratio")
    for L in (2, 3, 4):
        coarse, fine = cube(L, 48), cube(L, 72)
        cases = [(str(v), math.log(v)) for v in ((L+1)**2+1, 100)]
        cases += [(f"exp({v})", v) for v in (10, 20, 40, 80, 160, 320)]
        for label, s in cases:
            _, check = integrate(L, s, coarse)
            area, ratio = integrate(L, s, fine)
            delta = abs(ratio-check)
            print(f"{L},{label},{s:.12g},{area:.12e},{ratio:.12f},{delta:.2e}")
            if s == 320:
                assert abs(1-ratio) < 0.001


if __name__ == "__main__":
    run()
