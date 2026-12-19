"""Direct phase space convolution vs threshold PF series, no original code imported.
Run from scripts/ with python3 -B independent/check_cuts.py. Numerical tests, no interval bounds.
"""
from math import comb, sqrt
from mpmath import mp
import numpy as np
from numpy.polynomial.legendre import leggauss

mp.dps = 65

def phase_space(n,t,order):
    # rho = Im I/pi in D=2,4. Integrate over the invariant mass squared
    # of all but one particle, retaining the small excess near threshold.
    z,w=leggauss(order)
    phi,w=(z+1)*np.pi/4,w*np.pi/4
    ss,cc=np.sin(phi)**2,np.cos(phi)**2
    def step(k,E,excess):
        if k==2:
            rad=np.sqrt(excess)*E
            return 2/rad, rad/E**2
        a=(k-1)**2
        width=excess*(E+k-2)/(E+k)
        y=width[...,None]*ss
        rad=np.sqrt((width[...,None]*cc)*((E[...,None]+1)**2-a-y))
        jac=2*w*width[...,None]*np.sqrt(ss*cc)
        p,q=step(k-1,np.sqrt(a+y),y)
        return np.sum(jac*2*p/rad,axis=-1), np.sum(jac*q*rad,axis=-1)/E**2
    return step(n,np.asarray(sqrt(t)),np.asarray(t-n*n))

# P_i in ascending powers of H. The unscaled operator is sum t^(degree-i) P_i(-theta-1).
OPS={3:[[0,0,0,1],[-4,-18,-30,-20],[64,192,192,64]],
     4:[[0,0,0,0,1],[-5,-28,-63,-70,-35],[285,1088,1580,1036,259],
        [-900,-2700,-2925,-1350,-225]]}

def jet(L,t,terms):
    n=L+1
    T=n*n
    h=t-T
    beta=mp.mpf(L)/2-1
    ops=OPS[L]
    def monomial(q):
        # Expand the operator on h^q; index relative to q.
        z={}
        for i,row in enumerate(ops):
            vec={0:mp.mpf(1)}
            d=len(ops)-1-i
            for c in row:
                nv={}
                for shift,v in vec.items():
                    for k in range(d+1):
                        key=shift+k
                        z[key]=z.get(key,0)+c*v*comb(d,k)*T**(d-k)
                    nv[shift]=nv.get(shift,0)-(q+shift+1)*v
                    nv[shift-1]=nv.get(shift-1,0)-(q+shift)*T*v
                vec=nv
        assert z[-L]==0
        return z
    # From the quadratic and quartic terms of Phi in log coordinates.
    a=mp.pi**(mp.mpf(L)/2)/mp.gamma(mp.mpf(L)/2)/mp.mpf(n)**(mp.mpf(L-1)/2)
    residual={}
    jets=[mp.mpf(0)]*L
    for m in range(terms):
        q=beta+m
        z=monomial(q)
        key=m+1-L
        if m==0 or (L==4 and m==1):
            assert z[1-L]==0 and residual.get(key,0)==0
            b=a if m==0 else -a/(4*n)
        else:
            b=-residual[key]/z[1-L]
            if m==1:
                assert mp.almosteq(b,-a/(4*n))
        for shift,val in z.items():
            r=m+shift
            residual[r]=residual.get(r,0)+b*val
        v={0:b*h**q}
        for j in range(L):
            jets[j]+=sum(v.values())
            v2={}
            for shift,val in v.items():
                v2[shift]=v2.get(shift,0)+(q+shift)*val
                v2[shift-1]=v2.get(shift-1,0)+(q+shift)*val*T/h
            v=v2
    return jets

def shift(L,t,v):
    t=mp.mpf(t)
    if L==3:
        return ((t**3+6*t**2-72*t-256)*v[0]+2*(t-1)*(t**2+16*t-320)*v[1]
                +(t-16)*(t-4)*(t**2+40*t+64)*v[2]/t)/288
    assert L==4 and t==27
    return sum(v[j]*a/b for j,(a,b) in enumerate([(91253,720),(3433781,9720),
                                               (7551163,29160),(60658,3645)]))

if __name__=='__main__':
    checked_pairs = []
    for L,t in [(3,17),(3,20),(4,27)]:
        print("L=%d t=%d"%(L,t))
        pf_vals = {}
        for terms in [70,105]:
            v=jet(L,t,terms)
            y=shift(L,t,v)
            pf_vals[terms] = (v[0], y)
            print(" PF %3d terms A=%s D*A=%s"%(terms,mp.nstr(v[0],22),mp.nstr(y,22)))
        assert abs(pf_vals[105][0]/pf_vals[70][0] - 1) < mp.mpf("1e-18")
        assert abs(pf_vals[105][1]/pf_vals[70][1] - 1) < mp.mpf("1e-18")
        errs = {}
        for order in [16,32,48]:
            x1,x2=phase_space(L+1,t,order)
            err=max(abs(x1/float(v[0])-1),abs(x2/float(y)-1))
            errs[order] = err
            print(" phase-space order %2d: %.16g  %.16g  max relative diff %.3g"%(order,x1,x2,err))
            assert err < 1e-11 and x1 > 0 and x2 > 0
        checked_pairs.append((L, t))
    assert checked_pairs == [(3, 17), (3, 20), (4, 27)]
