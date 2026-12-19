"""Independent check of the finite field data. Run from the scripts/ directory with
python3 -B independent/four/check_frobenius.py (NumPy and SymPy required).
No imports from the manuscript scripts and no changes to the input files.
"""
import csv
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "frobenius.csv"
X, A, B, C = sp.symbols("X A B C")
DISC = sp.Poly(sp.discriminant(X**5-X**4+A*X**3+B*X**2-27*C*X+C, X), A, B, C)


class Field:
    """Integer table for F_p or F_p[u]/(u**2-d), with d=-1 when possible."""
    def __init__(self, p, deg):
        q = p**deg
        self.p, self.q, self.deg = p, q, deg
        d = next(k for k in range(p-1, 0, -1) if pow(k,(p-1)//2,p)==p-1)
        # Use wide integers for the tables before compression.
        v = np.arange(q, dtype=np.int64)
        x, y = v % p, v // p
        a, b = x[:, None], y[:, None]
        self.add = ((x+a) % p + p*((y+b) % p)).astype(np.int32)
        self.neg = ((-x) % p + p*((-y) % p)).astype(np.int32)
        self.sub = self.add[:, self.neg]
        self.mul = ((a*x+d*b*y) % p + p*((a*y+b*x) % p)).astype(np.int32)
        units = v[1:]
        self.inv = np.zeros(q, dtype=np.int32)
        base = units
        z = units**0
        n = q-2
        while n:
            if n % 2:
                z = self.mul[z,base]
            base = self.mul[base,base]
            n //= 2
        self.inv[units] = z
        assert np.all(self.mul[units,z]==1)
        self.chi = np.full(q, -1, dtype=np.int64)
        self.chi[self.mul[units,units]] = 1
        self.chi[0] = 0
        assert sum(self.chi.tolist())==0


def counts(F, tlist):
    """Count pairs by their discriminant, then join complementary tables.

    With s=x+y and r=1/x+1/y we have xy=s/r. For sr!=0 the number
    of ordered pairs is 1+chi(sr*(sr-4)). If s=r=0 it is q-1.
    Get triples directly by appending one variable to a pair.
    """
    q = F.q
    sr = F.mul
    pair = np.where(sr, 1 + F.chi[F.mul[sr, F.sub[sr,4 % F.p]]], 0)
    pair[0,0] = q-1
    assert pair.sum() == (q-1)**2
    s = F.sub[1,1:]
    r = F.sub[:,F.inv[1:]]
    triples = pair[s,r].sum(axis=1)
    h = np.where(sr, triples[sr], triples[0])
    h[0,0] = pair[F.neg[1:],F.neg[F.inv[1:]]].sum()
    assert h.sum() == (q-1)**3
    def point(table, t):
        if t:
            return int(table[1,t])
        # Both sums vanish or exactly one vanishes. Quotient by scaling.
        return int((table[0].sum()+table[:,0].sum()-table[0,0])//(q-1))
    def five(s,r):
        return int((pair*h[F.sub[s,:,None],F.sub[r,None,:]]).sum())
    return {t: (point(h,t), five(1,t) if t else (
        five(1,0)+five(0,1)+five(0,0)//(q-1))) for t in tlist}


def quintic_trace(F):
    """Direct sum of -chi(disc) over all (a,b,c), c!=0, also over F_{p^2}.
    This does not use the manuscript's Fourier correction or any tuple count.
    """
    p, q = F.p, F.q
    v = np.arange(q, dtype=np.int32)
    vp = [v**0]
    for _ in range(5):
        vp.append(F.mul[vp[-1], v])
    coeff = np.zeros((6,q,q-1), dtype=np.int32)
    for (i,j,k), scalar in DISC.terms():
        coeff[i] = F.add[coeff[i],F.mul[int(scalar)%p,F.mul[vp[j][:,None],vp[k][1:]]]]
    hist = np.zeros(3, dtype=np.int64)
    for a in range(q):
        val = coeff[5]
        for i in reversed(range(5)):
            val = F.add[F.mul[a,val],coeff[i]]
        hist += np.bincount((1+F.chi[val]).ravel(),minlength=3)
    assert hist.sum()==q*q*(q-1)
    trace = int(hist[0]-hist[2])
    print("q=%3d discriminant classes [-,0,+] = %s  trace = %d" % (q,hist.tolist(),trace))
    return trace


def main():
    with DATA.open() as f:
        entries = [tuple(int(x) if x else None for x in row) for row in list(csv.reader(f))[1:]]
    assert len(set(r[:2] for r in entries))==len(entries)
    good = 0
    good_t27 = 0
    count = 0
    for p in sorted(set(r[1] for r in entries)):
        rows = [r for r in entries if r[1]==p]
        ts = {r[0]%p for r in rows}
        bydeg = {}
        direct = {}
        for d in [1,2]:
            F = Field(p,d)
            bydeg[d] = counts(F,ts)
            if p in (7,19):
                direct[d] = quintic_trace(F)
        for row in rows:
            t, _, n5, n3, n52, n32, a, a2, b, disc, c1, c0 = row
            assert bydeg[1][t%p] == (n3,n5)
            assert bydeg[2][t%p] == (n32,n52)
            count += 1
            if p<=5 or t%p in {0,1,9%p,25%p}:
                assert row[6:]==(None,)*6
                continue
            good += 1
            if t == 27:
                good_t27 += 1
            for q, expected, u, v in [(p,a,n3,n5),(p*p,a2,n32,n52)]:
                assert expected == q**3-9*q**2+25*q-19-v+4*q*u
            if t==27 and p in (7,19):
                assert (a,a2)==(direct[1],direct[2])
                print("f_%d = %s" % (p,X**4-a*X**3+b*X**2+c1*X+c0))
            assert 2*b==a*a-a2 and disc==a*a-4*(b-2*p**3)
            assert c1==-a*p**3 and c0==p**6
    assert count == 50, f"Expected 50 prime/quadratic count pairs, got {count}"
    assert good == 31, f"Expected 31 good-reduction polynomial rows across all 5 parameters, got {good}"
    assert good_t27 == 7, f"Expected 7 good-reduction polynomial rows at t=27, got {good_t27}"
    print("Verified %d prime/quadratic count pairs and %d polynomial rows (%d at t=27)." % (count,good,good_t27))


if __name__=="__main__":
    main()
