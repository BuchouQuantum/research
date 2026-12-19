"""Count banana fibers and compute the four-dimensional sign summand at good p."""
import csv
import itertools
from pathlib import Path

import numpy as np

FIBERS = (26, 27, 28, 29, 31)
PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
HEADER = "t p N5 N3 N5_2 N3_2 a a2 b D c1 c0".split()


def field(p, degree):
    """Encode a+b*w by a+p*b, where w^2 is a nonsquare for degree 2."""
    assert degree in (1, 2) and p > 2
    q = p**degree
    d = next(i for i in range(2, p) if pow(i, (p-1)//2, p) == p-1)
    a = np.arange(q, dtype=np.int64) % p
    b = np.arange(q, dtype=np.int64) // p
    sub = (a[:, None]-a) % p + p*((b[:, None]-b) % p)
    mul = (a[:, None]*a + d*b[:, None]*b) % p + p*((a[:, None]*b + b[:, None]*a) % p)
    inv = np.argmax(mul == 1, axis=1)
    assert np.all(mul[np.arange(1, q), inv[1:]] == 1)
    return sub, mul, inv


def counts(p, degree):
    """Count ordered m-tuples with sums s of elements and r of inverses.

    State t<q stands for (1,t), state q for (0,0). Inversion identifies
    (0,1) with (1,0). The product s*r classifies pairs with s,r nonzero.
    Convert to counts modulo simultaneous scaling, including the zero fiber.
    """
    q = p**degree
    assert (q-1)**5 < 2**63
    sub, mul, inv = field(p, degree)
    s = sub[np.r_[np.ones(q, dtype=int), 0], 1:]
    r = sub[np.r_[np.arange(q), 0]][:, inv[1:]]
    index = mul[s, r]
    index[(s == 0) & (r == 0)] = q
    row = np.zeros(q+1, dtype=np.int64)
    row[q] = 1
    result = {}
    for m in range(1, 6):
        row = row[index].sum(axis=1)
        assert (q-1)*(int(row[:q].sum()) + int(row[0])) + int(row[q]) == (q-1)**m
        if m in (3, 5):
            hist = list(map(int, row[:q]))
            assert int(row[q]) % (q-1) == 0
            hist[0] = 2*hist[0] + int(row[q])//(q-1)
            assert sum(hist) == (q-1)**(m-1)
            result[m] = hist
    return result


def direct_counts(p):
    """Independent literal enumeration in the x_5=1 chart over F_p."""
    inv = [0] + [pow(j, -1, p) for j in range(1, p)]
    hist = [0]*p
    for x in itertools.product(range(1, p), repeat=4):
        hist[(1 + sum(x))*(1 + sum(inv[i] for i in x)) % p] += 1
    return hist


def trace(q, n3, n5):
    return q**3 - 9*q*q + 25*q - 19 - n5 + 4*q*n3


def good(t, p):
    return p > 5 and all((t-u) % p for u in (0, 1, 9, 25))


def compute(primes=PRIMES, fibers=FIBERS):
    for p in primes:
        fp, fp2 = counts(p, 1), counts(p, 2)
        if p <= 19:
            assert direct_counts(p) == fp[5]
        for t in fibers:
            i = t % p
            base = (t, p, fp[5][i], fp[3][i], fp2[5][i], fp2[3][i])
            if not good(t, p):
                yield base + (None,)*6
                continue
            a = trace(p, fp[3][i], fp[5][i])
            a2 = trace(p*p, fp2[3][i], fp2[5][i])
            assert (a*a-a2) % 2 == 0
            b = (a*a-a2)//2
            # Weil bound |a|+sqrt(D) <= 4 sqrt(p^3), checked over Z.
            disc = a*a - 4*(b-2*p**3)
            margin = 16*p**3-a*a-disc
            assert disc >= 0 and margin >= 0 and margin**2 >= 4*a*a*disc
            yield base + (a, a2, b, disc, -a*p**3, p**6)


def save(rows):
    with Path(__file__).with_suffix(".csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(rows)


if __name__ == "__main__":
    data = list(compute())
    save(data)
    print(len(data), "point-count pairs,", sum(r[6] is not None for r in data),
          "good-reduction polynomials written to frobenius.csv")
