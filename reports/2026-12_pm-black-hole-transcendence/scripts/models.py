"""Algebraic identities, direct small-field checks and the banana comparison."""
from csv import DictReader
from functools import cache
from math import comb
import sympy as sp

from traces import MOD, fields


def algebra():
    x, y, D = sp.symbols("x y D")
    gamma = (x+1/x)/2
    z = -(gamma**2-1)/1024
    w = z/(1+1024*z)**2
    W = -16*x**2*(1-x**2)**2/(1-6*x**2+x**4)**2
    assert sp.cancel(4096*w-W) == 0
    assert sp.cancel(W+4*(gamma**2-1)/(2-gamma**2)**2) == 0
    assert sp.cancel((1-W)*(1-6*x**2+x**4)**2-(1+x*x)**4) == 0
    half = sp.Rational(1, 2)
    assert gamma.subs(x, half) == sp.Rational(5, 4)
    assert W.subs(x, half) == -sp.Rational(576, 49)

    # Conjugate the displayed PF2CY3 operator in y=1024z by (1+y)^(-1/2)
    # and change to W=4y/(1+y)^2.  D denotes the Euler operator on W.
    op = (D**4 - y**3*(D+half)**4
          - y*(192*D**4+128*D**3+112*D**2+48*D+7)/64
          + y*y*(192*D**4+256*D**3+208*D**2+64*D+7)/64)
    W_y = 4*y/(1+y)**2
    t = half/2
    had = (D**4 - W_y*(D+t)*(D+3*t)*(2*D**2+2*D+13*t*t)
           + W_y**2*(D+t)*(D+3*t)*(D+5*t)*(D+7*t))
    a, h = sp.Poly(op, D), sp.Poly(had, D)
    v, result = [sp.Integer(1)], [0]*5
    for i in range(5):
        for j, c in enumerate(v):
            result[j] += c*a.nth(i)
        nxt = [0]*(len(v)+1)
        for j, c in enumerate(v):
            nxt[j] += sp.cancel(y*c.diff(y)-y*c/(2*(1+y)))
            nxt[j+1] += sp.cancel(c*(1-y)/(1+y))
        v = nxt
    for j in range(5):
        assert sp.cancel(result[j]-(1-y)**3*h.nth(j)) == 0

    # Hadamard recurrence. E_n/E_(n-1)=(n-3/4)(n-1/4)/n^2.
    # Verify the Euler equation for G(s)=E(s/(s-1))/(1-s).
    s = sp.Symbol("s")
    ell = D**2-s/(s-1)*(D+t)*(D+3*t)
    v = 1/(1-s)
    dv = s*v.diff(s)+v*D/(1-s)
    ddv = s*dv.diff(s)+dv*D/(1-s)
    transformed = (1-s)**2*ddv-2*s*(1-s)*dv+(s*s-13*s/16)*v
    assert sp.cancel(transformed-ell) == 0
    return dict(gamma=str(gamma), z=str(sp.factor(z)), w=str(sp.factor(w)),
                W=str(sp.factor(W)), PF2_pullback=True, elliptic_pullback=True,
                at_half=dict(gamma="5/4", v_over_c="3/5", t="1/16",
                             W="-576/49", twist="7/16"))


@cache
def hasse(p, family):
    """Independent mod-p period checks. All binomial coefficients are integers."""
    if family == "1SF":
        return [comb(2*n, n)**4*pow(256, -n, p) % p for n in range(p)]
    e = [comb(4*n, 2*n)*comb(2*n, n)*pow(64, -n, p) % p for n in range(p)]
    g = [sum((-1)**m*comb(n, m)*e[m] for m in range(n+1)) % p for n in range(p)]
    return [a*b % p for a, b in zip(e, g)]


def check_period(p, family, arg, u):
    h = 0
    for c in reversed(hasse(p, family)):
        h = (arg*h+c) % p
    assert h == u.get("hadamard", u["trace"]) % p
    return h


def direct_checks():
    assert sp.isprime(MOD)
    assert all(pow(3, (MOD-1)//u, MOD) != 1 for u in sp.factorint(MOD-1))
    sizes = []
    for p in (3, 5, 7, 11, 13, 17):
        for f in fields(p):
            c = f.chi
            squares = {f.mul(x, x) for x in range(1, f.q)}
            assert all(c[x] == (1 if x in squares else -1) for x in range(1, f.q))
            U = range(f.q)
            for t in U:
                assert -f.L[t] == sum(c[x]*c[f.sub(x, 1)]*c[f.sub(x, t)] for x in U)
                assert -f.E[t] == sum(c[x]*c[f.sub(f.power(f.sub(x, 1), 2), t)] for x in U)
            # Direct cyclic square by index, independent of NTT and of elliptic sums.
            vals = [0]*(f.q-1)
            for x in range(1, f.q):
                vals[f.logs[x]] = c[f.sub(x, p-1)]
            pair = [sum(a*vals[i-j] for j, a in enumerate(vals)) for i in range(f.q-1)]
            for t in range(2, p):
                assert f.greene(t) == -sum(a*pair[f.logs[t]-j] for j, a in enumerate(pair))
            sizes.append(f.q)
    return sizes


BANANA = dict(t=27, p=11, N5=730, N3=6, N5_2=1708610, N3_2=138,
              a=32, a2=980, b=22, D=11584, c1=-42592, c0=1771561)


def banana_counts(f, t):
    """Direct two- and three-tuple tables for sum and reciprocal sum."""
    q = f.q
    sub = [[f.sub(i, j) for j in range(q)] for i in range(q)]
    neg = sub[0]
    add = [row[:] for row in zip(*(sub[j] for j in neg))]
    # add[x][y] = y - (-x)
    pairs, triples = [0]*(q*q), [0]*(q*q)
    for x in range(1, q):
        for y in range(1, q):
            pairs[q*add[x][y]+add[f.inv[x]][f.inv[y]]] += 1
    for i, n in enumerate(pairs):
        if n:
            a, b = divmod(i, q)
            for z in range(1, q):
                triples[q*add[a][z]+add[b][f.inv[z]]] += n
    assert sum(pairs) == (q-1)**2 and sum(triples) == (q-1)**3
    n5 = sum(n*triples[q*sub[1][i//q]+sub[t][i % q]] for i, n in enumerate(pairs))
    return triples[q+t], n5


def banana(csv_path):
    if csv_path:
        with csv_path.open(encoding="utf-8", newline="") as src:
            row, = [dict((k, int(v)) for k, v in rec.items()) for rec in DictReader(src)
                    if rec["t"] == "27" and rec["p"] == "11"]
        assert row == BANANA
    else:
        row = BANANA
    p, t = row["p"], row["t"]
    assert p > 5 and t % p not in {j % p for j in (0, 1, 9, 25)}
    for f, suffix, key in zip(fields(p), ("", "_2"), ("a", "a2")):
        q = f.q
        n3, n5 = banana_counts(f, t % p)
        assert (n3, n5) == (row["N3"+suffix], row["N5"+suffix])
        assert q**3-9*q**2+25*q-19-n5+4*q*n3 == row[key]
    assert row["a"]**2-row["a2"] == 2*row["b"]
    return row
