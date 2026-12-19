"""Exact Frobenius traces. Field elements are a+p*b for a+b sqrt(d).
Only the Python standard library is used in the finite-field engine.
"""
from functools import cache
from math import isqrt

MOD = 998244353  # 119 * 2^23 + 1, primitive root 3


def ntt(v, inverse=False):
    """In-place radix-2 transform in Z/MOD, with exact inverse."""
    n = len(v)
    assert n & (n-1) == 0 and (MOD-1) % n == 0
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            v[i], v[j] = v[j], v[i]
    h = 1
    while h < n:
        stride = 2*h
        w = pow(3, (MOD-1)//stride, MOD)
        if inverse:
            w = pow(w, -1, MOD)
        for start in range(0, n, stride):
            factor = 1
            for i in range(start, start+h):
                u, z = v[i], v[i+h]*factor % MOD
                v[i], v[i+h] = (u+z) % MOD, (u-z) % MOD
                factor = factor*w % MOD
        h *= 2
    if inverse:
        u = pow(n, -1, MOD)
        for i in range(n):
            v[i] = u*v[i] % MOD


def convolution(f, g, p, rows):
    """Cyclic convolution on Z/p x Z/rows.
    Pad each row to stride 2*p-1, so linear convolution has no row
    carries. Fold in both dimensions before lifting signed coefficients.
    """
    assert len(f) == len(g) == p*rows
    bound = sum(map(abs, f))*max(map(abs, g))
    assert 2*bound < MOD
    stride = 2*p-1
    length = stride*(2*rows-1)
    size = 1 << (length-1).bit_length()

    def transform(v):
        a = [0]*size
        for j in range(rows):
            a[j*stride:j*stride+p] = v[j*p:j*p+p]
        ntt(a)
        return a

    a = transform(f)
    b = transform(g)
    c = [x*y % MOD for x, y in zip(a, b)]
    ntt(c, True)
    out = [0]*(p*rows)
    for i in range(length):
        out[i % stride % p + p*((i//stride) % rows)] += c[i]
    half = MOD//2
    out = [(x+half) % MOD - half for x in out]
    assert max(map(abs, out)) <= bound
    return out


def character_modulus(m, factors):
    """Exact auxiliary field, with a primitive m-th root. Trial division
    suffices here (largest m=2808 in verify.py; m=9408 at p=97). The integer lift uses |H| <= m^3.
    """
    prime = 2*m**3+1
    while any(prime % i == 0 for i in range(3, isqrt(prime)+1, 2)):
        prime += m
    for a in range(2, prime):
        root = pow(a, (prime-1)//m, prime)
        if all(pow(root, m//l, prime) != 1 for l in factors):
            assert pow(root, m, prime) == 1
            return prime, root
    raise ArithmeticError("no root of unity of the required order")


def mixed_dft(values, A, B, powers, modulus):
    """J_k = sum_j values[j] zeta^(jk), j=i+A*l, k=u+B*v.
    Direct length B and length A transforms cost O(AB(A+B)).
    """
    m = A*B
    ans = [0]*m
    table = [[powers[(B*v*i) % m] for i in range(A)] for v in range(A)]
    for u in range(B):
        weights = [powers[(u*A*l) % m] for l in range(B)]
        short = [(powers[u*i]*sum(x*y for x, y in zip(values[i::A], weights))) % modulus
                 for i in range(A)]
        for v, w in enumerate(table):
            ans[u+B*v] = sum(x*y for x, y in zip(short, w)) % modulus
    return ans


class Field:
    def __init__(self, p, degree):
        assert degree in (1, 2) and p > 2
        self.p, self.q = p, p**degree
        chi = [-1]*p
        chi[0] = 0
        for i in range(1, p):
            chi[i*i % p] = 1
        self.d = d = chi.index(-1)
        q = self.q
        self.chi = chi if degree == 1 else [
            chi[(a*a - d*b*b) % p] for b in range(p) for a in range(p)]
        self.inv = [0]*q
        kernel = [0]*q
        legendre, quartic = [0]*q, [0]*q
        for u in range(q):
            b, a = divmod(u, p)
            if u:
                norm_inv = pow((a*a-d*b*b) % p, -1, p)
                self.inv[u] = (a*norm_inv) % p + p*((-b*norm_inv) % p)
                assert self.mul(u, self.inv[u]) == 1
            kernel[(-a) % p + p*((-b) % p)] = self.chi[u]
            v = (a-1) % p + p*b
            legendre[u] = self.chi[u]*self.chi[v]
            quartic[self.mul(v, v)] += self.chi[u]
        # L(s) for y^2=u(u-1)(u-s), E(s) for y^2=u((u-1)^2-s).
        self.L, self.E = ([-x for x in convolution(f, kernel, p, q//p)]
                          for f in (legendre, quartic))
        assert self.L[1] == self.E[0] == 1 and self.E[1] == self.chi[p-2]
        assert all(x*x <= 4*q for x in self.L+self.E)
        self._jacobi_sums()

    def mul(self, u, v):
        p = self.p
        b, a = divmod(u, p)
        e, c = divmod(v, p)
        return (a*c + self.d*b*e) % p + p*((a*e + b*c) % p)

    def sub(self, u, v):
        p = self.p
        return (u % p - v % p) % p + p*((u//p - v//p) % p)

    def power(self, u, n):
        v = 1
        while n:
            if n & 1:
                v = self.mul(u, v)
            u = self.mul(u, u)
            n //= 2
        return v

    def _jacobi_sums(self):
        """Evaluate J(chi_2 chi,bar chi) for every multiplicative character.
        This path uses neither the elliptic tables nor the additive NTT.
        """
        m = self.q-1
        n, factors = m, []
        for l in range(2, isqrt(m)+1):
            if n % l == 0:
                factors.append(l)
                while not n % l:
                    n //= l
        if n > 1:
            factors.append(n)
        for g in range(2, self.q):
            if all(self.power(g, m//l) != 1 for l in factors):
                break
        u, powers = 1, []
        for _ in range(m):
            powers.append(u)
            u = self.mul(u, g)
        assert u == 1 and len(set(powers)) == m
        self.logs = [-1]*self.q
        for i, u in enumerate(powers):
            self.logs[u] = i
        self.generator = g
        self.aux, self.zeta = character_modulus(m, factors)
        self.roots = [pow(self.zeta, i, self.aux) for i in range(m)]
        values = [0]*m
        for z in range(2, self.q):
            j = (self.logs[z]-self.logs[self.sub(1, z)]) % m
            values[j] += (-1)**self.logs[z]
        A = self.p-1
        self.jacobi = mixed_dft(values, A, m//A, self.roots, self.aux)
        assert self.jacobi[0] == self.aux-1

    def greene(self, t):
        # H = (1-q)^(-1) sum_chi J(chi_2 chi,bar chi)^4 chi(t).
        # Orthogonality leaves at most (q-1)^3 signed terms. The unique
        # centered lift therefore gives the exact sum without a Weil bound.
        m, d, prime = self.q-1, self.logs[t], self.aux
        value = sum(pow(j, 4, prime)*self.roots[k*d % m]
                    for k, j in enumerate(self.jacobi))
        lift = (-value*pow(m, -1, prime)+prime//2) % prime-prime//2
        assert abs(lift) <= m**3
        return lift

    def first(self, t):
        assert 1 < t < self.p
        a = self.L
        interior = sum(a[s]*a[self.mul(t, self.inv[s])]
                       for s in range(2, self.q) if s != t)
        trace = -interior-2*a[t]
        h = self.greene(t)
        assert trace == h
        return dict(S=interior, elliptic=a[t], H=h, trace=trace,
                    generator=self.generator, aux_prime=self.aux, zeta=self.zeta)

    def second(self, W, twist):
        assert 1 < W < self.p and 0 < twist < self.p
        e = self.E
        # s=1 included with its nodal trace. At s=W, invariants vanish.
        # At s=0 both factors are unipotent with opposite local parameters.
        total = sum(e[s]*e[self.mul(W, self.inv[self.sub(W, s)])]
                    for s in range(1, self.q) if s != W)
        boundary = (1+self.q)*e[0]*e[1]
        raw = -total-boundary
        sign = self.chi[twist]
        return dict(sum_including_one=total, boundary0=boundary,
                    hadamard=raw, twist=sign, trace=sign*raw)


@cache
def fields(p):
    base, ext = Field(p, 1), Field(p, 2)
    for a, b in [(base.L, ext.L), (base.E, ext.E)]:
        assert all(b[t] == a[t]**2-2*p for t in range(2, p))
    return base, ext


def parameters(x, p):
    """Return the two normalized arguments and twisting unit, or None."""
    if p == 2 or x.denominator % p == 0:
        return None, None, None
    u = x.numerator*pow(x.denominator, -1, p) % p
    if not u:
        return None, None, None
    t = pow(u, 4, p)
    z1024 = -(u*u-1)**2*pow(4*u*u, -1, p) % p
    twist = (1+z1024) % p
    W = (4*z1024*pow(twist, -2, p) % p) if twist else None
    return t if t != 1 else None, W if W not in (0, 1) else None, twist


@cache
def compute(p, family, arg, twist):
    a, b = fields(p)
    if family == "1SF":
        u, v = a.first(arg), b.first(arg)
    else:
        assert family == "2SF"
        u, v = a.second(arg, twist), b.second(arg, twist)
        assert v["twist"] == 1
    diff = u["trace"]**2-v["trace"]
    assert diff % (2*p) == 0
    return u, v, diff//2
