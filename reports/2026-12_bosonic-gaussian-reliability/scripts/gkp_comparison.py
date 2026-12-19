#!/usr/bin/env python3
"""High-precision numerical checks and equal-energy GKP comparison. Run python3 -I -B evidence/gkp_comparison.py [--section ...].
All computations are deterministic. No input files, network, persistent disk caches, or RNG.
Natural logs except where specified. p is the lost fraction.
"""
import os
for _key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[_key] = '1'
import sys
import argparse
import math
import numpy as np
import scipy
from scipy import special as sp
from scipy.optimize import brentq
import mpmath as mp
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without -O to enable audit assertions")
mp.mp.dps = 65
H = np.sqrt(np.pi)
RADIUS = H/12
A = 0.6
GRID = (.001,.002,.003,.005,.0075,.01,.015,.02,.03,.05,.075,.1,.15,.2)
I2 = np.eye(2)


def say(*args):
    print(*args, flush=True)


def mag(a):
    return np.max(np.abs(a))


def cosine_mean(r):
    return mp.pi**2/(4*r**2) + r**2*(mp.mpf(1)/3-2/mp.pi**2)/2 - mp.mpf('0.5')


@lru_cache(None)
def gauss(n):
    return sp.roots_legendre(n)


def raw(t, smooth):
    if smooth:
        return (1-A*t*t)*np.exp(-A/(1-t*t))
    return np.cos(np.pi*t/2)


@lru_cache(None)
def norm(smooth):
    t, w = gauss(256)
    return np.sqrt(w @ (raw(t,smooth)**2)) if smooth else 1.


def fourier(y, r, smooth, nodes=256):
    # Unitary inverse Fourier transform of v(x/r)/sqrt(r).
    if not smooth:
        z = y*r/np.pi
        return np.sqrt(r/(2*np.pi))*(np.sinc(z-.5)+np.sinc(z+.5))
    t,w = gauss(nodes)
    return np.sqrt(r/(2*np.pi))/norm(True)*(np.cos(np.outer(y*r,t)) @ (w*raw(t,True)))


def weighted_hermites(x, weights, size):
    """Integrate real even states by the normalized three-term recurrence.
    Store 2**500 factors separately beyond the binary64 vacuum underflow
    radius. The 200-bit safety margin permits eight recurrence steps
    between checks in the ranges used here.
    """
    assert size % 2 == 0 and size <= 65536
    block = 500*np.log(2.)
    scale = np.floor(.5*x*x/block).astype(int)
    a = np.zeros_like(x)
    b = np.pi**(-.25)*np.exp(scale*block-.5*x*x)
    out = np.zeros((size,2))
    sq = np.sqrt(np.arange(size+1))
    xx = np.sqrt(2.)*x
    weights = np.ascontiguousarray(weights.T)
    for n in range(size):
        if n % 8 == 0:
            mask = (scale>0) & (np.maximum(abs(a),abs(b))>2.**300)
            a[mask] *= 2.**-500
            b[mask] *= 2.**-500
            scale[mask] -= 1
            live = scale==0
        if n%2 == 0:
            out[n] = weights @ (live*b)
        a,b = b,(xx*b-sq[n]*a)/sq[n+1]
    return out


def fock_coeffs(size, smooth=None, nodes=120, margin=14):
    """smooth=None gives undamped ideal square GKP samples for later filtering."""
    j = np.arange(math.ceil((np.sqrt(2*size)+margin)/H)+1)
    weights = I2[j%2]*(1+(j!=0).astype(int))[:,None]
    if smooth is None:
        return weighted_hermites(j*H,weights,size)
    t,w = gauss(nodes)
    y = H*j
    grid = y[:,None]+RADIUS*t
    wt = (np.sqrt(2*H*RADIUS)*fourier(y,RADIUS,smooth))[:,None]*weights
    wt = wt[:,None,:]*(w*raw(t,smooth)/norm(smooth))[None,:,None]
    return weighted_hermites(grid.ravel(),wt.reshape(-1,2),size)


def polar(v):
    gram = v.T @ v
    s,u = np.linalg.eigh(gram)
    assert min(s)>0
    return v @ ((u/np.sqrt(s)) @ u.T)


def moments(v):
    n = np.arange(len(v),dtype=float)
    return np.array([v.T @ (v*(n**j)[:,None]) for j in range(4)])


def energy(v):
    return np.sum(np.arange(len(v))[:,None]*v**2)/2


def tune_fock(ideal,target):
    n = np.arange(len(ideal))[:,None]
    def code(t):
        return polar(ideal*np.exp(-t*n))
    t = brentq(lambda x:energy(code(x))-target,0.,.1,xtol=1.e-17)
    v = code(t)
    assert abs(energy(v)-target)<2.e-10
    return v,t


def loss_rows(v,p,parity,limit):
    # Entries <i|E_l V|mu>. Both input columns have even Fock support.
    # The lost and retained photon counts have identical parity.
    k = np.arange(parity,limit,2)
    j = np.arange(parity,len(v),2)
    n = j[:,None]+k
    good = n < len(v)
    n[~good] = 0
    logfac = sp.gammaln(np.arange(len(v))+1.)
    logamp2 = (logfac[n] + (j*np.log1p(-p)-logfac[j])[:,None]
               + (k*np.log(p)-logfac[k]))
    # Normalize columns of the Stinespring isometry across all allowed l
    # analytically by the binomial theorem. Never condition on lost counts.
    amp = np.exp(.5*logamp2)*good
    return (amp[:,:,None]*v[n]).reshape(len(j),2*len(k))


def nonscalar(a):
    # Hilbert-Schmidt orthogonal projection removing I_2 tensor End(env).
    b = a.copy()
    d = (a[::2,::2]-a[1::2,1::2])*.5
    b[::2,::2],b[1::2,1::2] = d,-d
    return b


def petz_root(s):
    inf = np.sum(nonscalar(s)**2)/2
    fid = np.sum((s[::2,::2]+s[1::2,1::2])**2)/4
    return inf,fid


def petz_fock(v,p,full=False,svd=False):
    """Keep all n<N; l>=limit omitted only with tiny binomial tail.
    No threshold on eigenvalues apart from clipping negative roundoff.
    """
    size = len(v)
    assert mag(v[1::2])==0 and mag(v.T@v-I2)<5e-13
    limit = size
    if not full:
        # Uniform over n <= size-1, monotonicity of binomial survival.
        lo,hi = 0,size
        while hi-lo>1:
            mid = (lo+hi)//2
            if sp.bdtrc(mid-1,size-1,p)<1e-42:
                hi=mid
            else:
                lo=mid
        limit=hi
    inf=fid=0.
    for parity in range(2):
        b = loss_rows(v,p,parity,limit)
        if svd:
            _,sig,w = np.linalg.svd(b,full_matrices=False)
            root = (w.T*sig) @ w
        else:
            val,u = np.linalg.eigh(b.T@b)
            assert val[0]>-1e-12
            root = (u*np.sqrt(np.maximum(val,0)))@u.T
        e,f = petz_root(root)
        inf+=e
        fid+=f
    assert abs(inf+fid-1)<1e-10
    return inf,fid


def direct_recovery(v,p):
    """Small-cutoff check. Construct the recovery operators and sum
    squared traces, independently of the logical projection of sqrt(M).
    """
    n=len(v)
    errors=np.zeros((n,n,2))
    for j in range(n):
        for ell in range(j+1):
            errors[j-ell,ell]=v[j]*math.sqrt(comb(j,ell)*p**ell*(1-p)**(j-ell))
    assert mag(np.einsum('ija,ijb->ab',errors,errors)-I2)<1e-12
    u,_,w=np.linalg.svd(errors.reshape(n,-1),full_matrices=False)
    # Partial isometry of the data matrix, with an arbitrary isometric
    # extension on the kernel of the average output state.
    recovery=(u@w).reshape(n,n,2).transpose(1,2,0)
    assert mag(np.einsum('lai,laj->ij',recovery,recovery)-np.eye(n))<1e-12
    return np.sum(np.einsum('lai,ija->lj',recovery,errors)**2)/4


def energy_control(v,target):
    # Supplemental finite-code control only. No change to the main projection.
    n=np.arange(len(v))[:,None]/len(v)
    def code(b):
        return polar(v*(1+b*n))
    b=brentq(lambda x:energy(code(x))-target,0.,5.,xtol=1e-14)
    w=code(b)
    assert abs(energy(w)-target)<2e-10
    return w,b


def fock_table():
    # Compare true projections (fixed t), then remove the energy mismatch
    # introduced by the cuts in a separate finite-dimensional control.
    size=8192
    ideal=fock_coeffs(size)
    cos=fock_coeffs(size,False)
    bump=fock_coeffs(size,True,168)
    for v,s in ((cos,False),(bump,True)):
        ref=fock_coeffs(1024,s,216,18)
        err=mag(v[:1024]-ref)
        say("Hermite node/box change",s,err)
        assert err<2e-12
    t0=float(gkp_match(cosine_mean(mp.sqrt(mp.pi)/12))[0])
    def formatted(values,svd):
        # Flag potentially unresolved diagnostics; these are not confidence
        # intervals. The lattice algorithm treats small Gaussian errors.
        return ["%.9e%s"%(z,"?" if z<(1e-24 if svd else 1e-14) else "") for z in values]
    say("Fock infidelities; '?' flags small values at risk of numerical noise")
    for N in (1024,2048,4096,8192):
        c,b = polar(cos[:N]),polar(bump[:N])
        g = polar(ideal[:N]*np.exp(-t0*np.arange(N)[:,None]))
        gc,tc=tune_fock(ideal[:N],energy(c))
        gb,tb=tune_fock(ideal[:N],energy(b))
        say("N, projected mean cos,bump,gkp, equalized t_cos,t_bump",
            N,energy(c),energy(b),energy(g),tc,tb)
        say("p eps_cos eps_bump eps_G_fixed eps_G_at_cut_cos_mean eps_G_at_cut_bump_mean")
        for p in GRID:
            if N==8192 and p>.05:
                continue
            if N==2048 and p not in (.001,.01,.05,.1,.2):
                continue
            use_svd=p<=.05 and N>=2048
            results=[petz_fock(v,p,svd=use_svd)[0] for v in (c,b,g,gc,gb)]
            say(p,*formatted(results,use_svd))
            if N==1024 and p in (.001,.05,.2):
                alt=[petz_fock(v,p,svd=True)[0] for v in (c,b,g)]
                assert mag(np.array(alt)-results[:3])<2e-12
    r=mp.sqrt(mp.pi)/12
    ec,eb=float(cosine_mean(r)),float(bump_moments(r)[0])
    N=4096
    c,x=energy_control(cos[:N],ec)
    b,y=energy_control(bump[:N],eb)
    gc,tc=tune_fock(ideal[:N],ec)
    gb,tb=tune_fock(ideal[:N],eb)
    say("additional fixed-target controls at N=4096: slopes,t",x,y,tc,tb)
    say("p adapted_cos adapted_bump G_at_cos_target G_at_bump_target")
    for p in GRID:
        results=[petz_fock(v,p,svd=p<=.05)[0] for v in (c,b,gc,gb)]
        say(p,*formatted(results,p<=.05))
    for v in (cos,bump,ideal):
        v=polar(v[:96])
        for p in (.001,.05,.2):
            assert abs(petz_fock(v,p,True,True)[0]-petz_fock(v,p)[0])<1e-12
            assert abs(petz_fock(v,p,True,True)[1]-direct_recovery(v,p))<1e-12
    say("explicit CPTP recovery checks: 9")


def tail_table():
    for sm in (False,True):
        v=fock_coeffs(32768,sm,168)
        say("unnormalized raw spectral sums: smooth,N,P(n>=N),N1,N2,N3,offdiag/diag max")
        for N in (256,512,1024,2048,4096,8192,16384,32768):
            mm=moments(v[:N])
            z=np.trace(mm,axis1=1,axis2=2)*.5
            say(sm,N,"%.9g"%(1-z[0]),*("%.10g"%x for x in z[1:]),
                "%.3g"%max(mag(m-x*I2)/x for m,x in zip(mm,z)))
            assert 0<z[0]<=1+1e-12
        # Compare quadrature including the last turning points.
        diff=mag(v-fock_coeffs(32768,sm,216,18))
        say("max raw coefficient change",diff)
        assert diff<2e-12


def theta_energy(t,cut=4):
    # Normalization 1/(1-exp(-2t)) times G = a I + b(X+Z).
    # a from even-even, b from even-odd. Odd-odd cancels by reflection.
    scale = mp.pi*mp.coth(t)/4
    fac = mp.pi/(4*mp.sinh(t)**2)
    a=b=da=db=mp.mpf(0)
    for k in range(-cut,cut+1,2):
        for l in range(-cut,cut+1):
            d=k*k+l*l
            r=(-1)**((k//2)*l % 2)*mp.exp(-scale*d)
            if l%2:
                b+=r
                db+=fac*d*r
            else:
                a+=r
                da+=fac*d*r
    n0=1/mp.expm1(2*t)
    eig = [(n0-(da+x*db)/(2*(a+x*b))) for x in (mp.sqrt(2),-mp.sqrt(2))]
    return sum(eig)/2, eig[1]-eig[0], a,b


def gkp_match(target):
    with mp.workdps(245):
        t=mp.log1p(1/target)/2
        for _ in range(3):
            energy0=theta_energy(t)[0]
            t+=(energy0-target)/(2*target*(1+target))
        e,split,a,b=theta_energy(t)
        assert abs(e-target)<mp.mpf('1e-225')
        assert abs(theta_energy(t,6)[0]-e)<mp.mpf('1e-225')
        rootp=1/mp.sqrt(a+mp.sqrt(2)*b)
        rootm=1/mp.sqrt(a-mp.sqrt(2)*b)
        x=float((rootp-rootm)/(2*mp.sqrt(2)))
        y=float((rootp+rootm)/2-1)
        corr=np.array([[x+y,x],[x,y-x]])
        return t,split,corr


def displacement_diagonals(x,J):
    """Lower diagonals of D(sqrt(x)), including the Gaussian.
    Normalized associated Laguerre recurrence along each diagonal.
    """
    d=np.arange(0,J,2)
    log0=.5*(-x+d*np.log(x)-sp.gammaln(d+1))
    # Renormalize using logs for long diagonals, including their invisible heads.
    exponent=np.minimum(log0,0.)
    curr=np.exp(log0-exponent)
    prev=np.zeros_like(curr)
    rad=np.zeros((J,len(d)))
    for n in range(J):
        m=(J-n+1)//2
        if n%16==0:
            scale=np.maximum(abs(curr),abs(prev))
            scale[scale<1.e30]=1.
            curr/=scale
            prev/=scale
            exponent+=np.log(scale)
        rad[n,:m]=curr[:m]*np.exp(exponent[:m])
        prev,curr=curr,((2*n+1+d-x)*curr-np.sqrt(n*(n+d))*prev)/np.sqrt((n+1)*(n+1+d))
    assert mag(rad)<1.00001
    return rad


def square_block(t,p,corr,J,K):
    """M=S(I+H)S from the square-lattice overlap formula.
    Real basis and (environment number, logical bit) order. See proofs/main.md §10.2.
    G^{-1/2} = I + corr. The vacuum-lattice correction is kept separately.
    """
    q2=np.exp(-2*t)
    s=-np.expm1(-2*t)+p*q2
    r=p*q2/s
    beta=np.pi*(1-p)*q2/(4*s)
    inv=I2+corr
    diag=2*corr+corr@corr
    mats={}
    # Sum exactly over opposite lattice points on the even diagonals.
    d=np.arange(0,J,2)
    for k,l in product(range(-K,K+1),repeat=2):
        m=k*k+l*l
        if m==0:
            continue
        phase=np.exp(1j*d*np.arctan2(l,k))
        v=mats.setdefault(m,np.zeros((len(d),2,2),dtype=complex))
        for nu in range(2):
            v[:,(nu+k)%2,nu]+=phase*(-1j)**((l*(2*nu+k))%4)
    i,j=np.tril_indices(J)
    keep=(i-j)%2==0
    i,j=i[keep],j[keep]
    delta=(i-j)//2
    lower=np.zeros((len(i),2,2))
    lower[delta==0]=diag
    for m,v in mats.items():
        assert mag(v.imag)<1.e-10
        coeff=inv @ v.real @ inv
        rad=displacement_diagonals(m*np.pi/(2*s),J)
        lower+=np.exp(-beta*m)*rad[j,delta,None,None]*coeff[delta]
    HH=np.zeros((J,2,J,2))
    HH[i,:,j,:]=lower
    HH[j,:,i,:]=lower.transpose(0,2,1)
    return HH.reshape(2*J,2*J),r


def gkp_petz(t,p,corr,extra=0):
    """Solve the positive-root equation in scaled coordinates, using a
    posteriori weighted Sylvester residuals and bounds for BOTH tails.
    Error estimates refer to exact arithmetic on the retained entries.
    """
    t=float(t)
    q2=np.exp(-2*t)
    s=-np.expm1(-2*t)+p*q2
    r=p*q2/s
    beta=np.pi*(1-p)*q2/(4*s)
    # The two-sided 1D Gaussian sum is bounded by 1+2u/(1-u^3).
    u=np.exp(-beta)
    c=np.linalg.norm(corr,2)
    a=2*u/(1-u**3)
    D=2*c+c*c+(1+c)**2*a*(2+a)
    assert 0<D<.4
    # Choose a target for sqrt(error), then verify it a posteriori.
    goal=1.e-10*np.exp(-beta-np.pi/(4*s)*(1-np.sqrt(r))/(1+np.sqrt(r)))
    def tail(K):
        return 4*(1+c)**2*(1+a)*np.exp(-beta*(K+1)**2)/(1-u**(2*K+3))
    K=1
    while tail(K)>goal:
        K+=1
    K+=extra
    J=math.ceil(2*np.log(goal/D)/np.log(r))+extra*12
    h,r=square_block(t,p,corr,J,K)
    sig=np.repeat(np.sqrt(1-r)*r**(.5*np.arange(J)),2)
    eps=linear=resid=0.
    for parity in range(2):
        keep=np.arange(2*J)//2%2==parity
        v=sig[keep]
        h0=h[keep,:][:,keep]
        frac=v[None,:]/(v[:,None]+v[None,:])
        y=frac*h0
        linear+=petz_root(v[:,None]*y)[0]
        for it in range(100):
            # X = S Y, X^2 = S Y Y^T S when X is symmetric.
            z=frac*(h0-y@y.T)
            delta=np.linalg.norm(v[:,None]*(z-y))
            if delta<goal:
                break
            y=z
        else:
            raise ArithmeticError("square-root fixed point failed")
        resid+=delta*delta/2
        rootshift=v[:,None]*y
        assert mag(rootshift-rootshift.T)<goal
        # Check both B >= 0.5 S and B^2 >= 0.25 S^2 for B=S+X.
        # The former alone would not justify squaring a Loewner inequality.
        np.linalg.cholesky(.5*np.eye(len(v))+rootshift/np.sqrt(np.outer(v,v)))
        rel=np.eye(len(v))+y
        np.linalg.cholesky(rel@rel.T-.25*np.eye(len(v)))
        eps+=petz_root(rootshift)[0]
    rem=2*(np.sqrt(resid)+tail(K)+np.sqrt(2)*D*r**(.5*J))
    assert rem < 2e-7*np.sqrt(eps)
    return eps,linear,rem/np.sqrt(eps),J,K


def nearest_shell(t,p):
    """Independent multiprecision nearest-neighbour linearization via Mehler.
    At small p, retained here as a diagnostic only, never as the full answer.
    """
    with mp.workdps(90):
        p=mp.mpf(str(p))
        q2=mp.exp(-2*t)
        s=1-(1-p)*q2
        r=p*q2/s
        x=mp.pi/(2*s)
        z=2*mp.sqrt(r)*x/(1-r)
        tot=mp.besseli(0,z)
        for d in range(2,2000,2):
            term=2*mp.besseli(d,z)/mp.cosh(d*mp.log(r)/4)**2
            tot+=term
            if term<tot*mp.mpf('1e-60'):
                break
        return 2*(mp.exp(-(1-p)*q2*x-x*(1+r)/(1-r))*tot
                  -mp.exp(-mp.pi*mp.coth(t)/2))


def gkp_table(smooth=False):
    target=energy_target(smooth)
    t,split,corr=gkp_match(target)
    say("GKP target, damping t, logical energy splitting",*[mp.nstr(x,22) for x in (target,t,split)])
    ideal=fock_coeffs(6144)
    v=polar(ideal*np.exp(-float(t)*np.arange(len(ideal))[:,None]))
    assert abs(energy(v)-float(target))<1e-10
    say("p Petz_epsilon linear residual_in_sqrt_relative J K comb_upper_Petz comb_sharp_upper_Petz")
    for p in GRID:
        e,lin,res,J,K=gkp_petz(t,p,corr)
        u=2*np.exp(-9*np.pi*(1-p)/(128*p))
        sharp=2*np.exp(-25*np.pi*(1-p)/(288*p))
        say("%.5g %.10e %.10e %.3g %d %d %.6g %.6g"%(p,e,lin,res,J,K,u,sharp))
        if p in (.001,.01,.05,.2):
            H0,r0=square_block(float(t),p,corr,20,5)
            s=np.repeat(np.sqrt((1-r0)*r0**np.arange(20)),2)
            theory=np.outer(s,s)*(np.eye(40)+H0)
            for par in range(2):
                sub=np.arange(40)//2%2==par
                rows=loss_rows(v,p,par,20)
                assert mag(rows.T@rows-theory[sub,:][:,sub])<2e-12
        if p in (.001,.01):
            check=float(nearest_shell(t,p))
            say("nearest shell mp vs full linear relative",abs(check/lin-1))
            assert abs(check/lin-1)<1e-10
            assert abs(gkp_petz(t,p,corr,1)[0]/e-1)<1e-9
        if p in (.075,.1,.15,.2):
            f=petz_fock(v,p)[0]
            say("direct Fock N=6144",f,"relative",abs(f/e-1))
            assert abs(f/e-1)<1e-6

# -------- Arithmetic audit of the original algebraic test set --------
def plane_audit(q):
    hist=Counter()
    incidence=Counter()
    # Unique RREF bases, retaining only symplectically isotropic spans.
    for i,j in combinations(range(4),2):
        free=[(row,c) for row,pivot in enumerate((i,j))
              for c in range(pivot+1,4) if c!=j]
        for values in product(range(q),repeat=len(free)):
            x,y=[int(i==a) for a in range(4)],[int(j==a) for a in range(4)]
            for (row,c),v in zip(free,values):
                (x,y)[row][c]=v
            if (x[0]*y[2]+x[1]*y[3]-x[2]*y[0]-x[3]*y[1])%q:
                continue
            span={tuple((a*u+b*v)%q for u,v in zip(x,y))
                  for a,b in product(range(q),repeat=2) if a or b}
            assert len(span)==q*q-1
            incidence.update(span)
            hist[min([q*q]+[sum(min(v,q-v)**2 for v in z) for z in span])]+=1
    expected={3:{1:12,2:24,3:4},
              11:{1:44,2:120,3:128,4:64,5:216,6:256,7:128,9:160,10:304,11:12,13:32}}
    assert hist==expected[q] and sum(hist.values())==(1+q)*(1+q*q)
    assert len(incidence)==q**4-1 and set(incidence.values())=={q+1}
    if q==11:
        assert 2<F(2*q*7,3*22)<F(2*q,9)<3
        assert sum(hist[k] for k in hist if k>=3)==1300
    say("planes",q,sum(hist.values()),"incidence",q+1,dict(sorted(hist.items())))


def pauli_audit():
    roots=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
    orbit={}
    for i,j,u,v in product(range(2),range(2),range(3),range(3)):
        orbit[i+2*u,j+2*v]=(2*i+j,2*((u+v)*(i+u)+(u+2*v)*(j+v)))
    assert len(orbit)==36
    hits=0
    for x,y,z,w in product(range(6),repeat=4):
        matrix=[[[0,0] for _ in range(4)] for _ in range(4)]
        for (i,j),(col,f) in orbit.items():
            row,g=orbit[(i+x)%6,(j+y)%6]
            a,b=roots[(f-g+i*z+j*w)%6]
            matrix[row][col][0]+=a
            matrix[row][col][1]+=b
        nz=[(i,j) for i,j in product(range(4),repeat=2) if matrix[i][j]!=[0,0]]
        ok=(z-x-y)%3==0 and (w-x-2*y)%3==0
        assert bool(nz)==ok
        if ok:
            assert len(set(i for i,j in nz))==len(set(j for i,j in nz))==len(nz)==4
            assert all(a*a+a*b+b*b==81 for i,j in nz for a,b in [matrix[i][j]])
            hits+=1
        if x==y==z==w==0:
            assert all(matrix[i][j]==[9*int(i==j),0] for i,j in product(range(4),repeat=2))
    assert hits==144
    say("compressed Paulis: monomial",hits,"zero",6**4-hits)


def loss_step(state,root,inverse):
    # Matrix units in the factorial-scaled basis.
    out=Counter()
    p=root**2
    for (a,b),val in state.items():
        for k in product(*(range(min(i,j)+1) for i,j in zip(a,b))):
            u,v=[tuple(x-y for x,y in zip(t,k)) for t in (a,b)]
            power=-(sum(a)+sum(b)) if inverse else sum(u)+sum(v)
            coeff=(p-1 if inverse else 1-p)**sum(k)
            out[u,v]+=val*root**power*coeff/prod(map(factorial,k))
    return {k:v for k,v in out.items() if v}


def inverse_audit():
    cases=0
    states=[a for a in product(range(5),repeat=2) if sum(a)<=4]
    for r in (F(1,9),F(1,2),F(2,3),F(9,10)):
        for key in product(states,repeat=2):
            mat={key:F(1)}
            for inv in (False,True):
                assert loss_step(loss_step(mat,r,inv),r,not inv)==mat
                cases+=1
    assert cases==1800
    say("inverse compositions",cases)
    # Physical matrix units |a><a|. The signed inverse saturates the bound.
    count=0
    for p in (F(1,1000),F(1,5),F(1,2),F(99,100)):
        for a in product(range(13),repeat=2):
            n=sum(a)
            if n>12:
                continue
            l1=total=0
            for k in product(*(range(j+1) for j in a)):
                weight=p**(-n)*(p-1)**sum(k)*prod(comb(j,i) for j,i in zip(a,k))
                total+=weight
                l1+=abs(weight)
            assert total==1 and l1==((2-p)/p)**n
            count+=1
        say("p, inverse norm at M=4, Eq12 at F=.9 K=2",p,((2-p)/p)**4,
            float(F(13,20)**2/4*(p/(2-p))**8))
    say("physical inverse diagonal tests",count)


def seed_audit():
    def coefficient(j,moment,exponent):
        return sum(moment(k)*(-1)**k*(-exponent)**(j-k)/(factorial(k)*factorial(j-k))
                   for k in range(j+1))
    cases=0
    for n,j in product(range(8),range(10)):
        for beta,conj in ((F(1,13),False),(F(4,7),False),(F(1,13),True),(F(3),True)):
            gamma=1+beta if conj else 1-beta
            for seed in (F(1,3),F(1),F(13,2)):
                t=(seed+gamma)/beta
                lhs=coefficient(j,lambda k:F(comb(n+k if conj else n,k)),(1+seed)/(2*beta))
                rhs=coefficient(j,lambda k:F(comb(n,k)),(1+t)/2)
                assert lhs==rhs
                cases+=1
    assert cases==960
    say("seed coefficients",cases)
    count=0
    for m,D in product(range(1,65),(33,35,40,55,64,99,128,256)):
        J=m*D//16
        assert 2*comb(m+J,m)<=D**m
        assert F(m*(D-32),64*(J+1))<=F(1,4)
        count+=1
    assert count==512 and 33**33*5**32<32**32*6**32
    assert 8*F(1,12)**2<(1-2*F(3,8))**2
    assert F(2,3)*F(3,8)**2==F(3,32)
    assert F(3,256)-F(3,4*128)==F(3,512)
    say("rank and Markov checks",count,"geometric and Chernoff constants OK")


def env_char(beta,amp,xq,xp,N=640):
    # Trace out the signal in a two-mode number expansion. Vacuum and
    # one-photon components share an output row at adjacent environment n.
    alpha=(-xp+1j*xq)/mp.sqrt(2)
    x=abs(alpha)**2
    if amp:
        G=1+beta
        ratio=mp.sqrt(beta/G)
        c0=1/mp.sqrt(2*G)
        c1=1j/(mp.sqrt(2)*G)
        z=mp.mpc(0)
        l0,l1=mp.mpf(0),mp.mpf(1)
        m0,m1=mp.mpf(0),mp.mpf(1)
        missing=(beta/G)**N*(2+N/G)/2
        assert 2*mp.sqrt(missing)<mp.mpf('1e-35')
        for n in range(N):
            # Row for environment n: amplitudes c0, sqrt(n+1)c1.
            z+=(abs(c0)**2+(n+1)*abs(c1)**2)*l1
            if n+1<N:
                rho=c1*mp.conj(c0*ratio)
                z+=(rho*alpha-mp.conj(rho*alpha))*m1
            l0,l1=l1,((2*n+1-x)*l1-n*l0)/(n+1)
            m0,m1=m1,((2*n+2-x)*m1-(n+1)*m0)/(n+1)
            c0*=ratio
            c1*=ratio
    else:
        # B rows, E columns, signal input (1,i)/sqrt(2).
        U=mp.matrix([[1,1j*mp.sqrt(beta)],[1j*mp.sqrt(1-beta),0]])/mp.sqrt(2)
        D=mp.matrix([[1,-mp.conj(alpha)],[alpha,1-x]])
        tmp=U.conjugate()*D*U.T
        z=tmp[0,0]+tmp[1,1]
    return z*mp.exp(-x/2)


def env_audit():
    for amp in (False,True):
        errors=[]
        for beta in ([mp.mpf(1)/13,mp.mpf(4)/7,mp.mpf(9)/10] if not amp else
                     [mp.mpf(1)/13,mp.mpf(4)/7,mp.mpf(3)]):
            gamma=1+beta if amp else 1-beta
            for q,k in [(0,1),(1,-2),(-3,1),(2,0),(4,5)]:
                q,k=mp.mpf(q)/4,mp.mpf(k)/4
                r2=q*q+k*k
                inp=(1-r2/4+1j*k/mp.sqrt(2))*mp.exp(-r2/4)
                u,v=q/mp.sqrt(beta),k/mp.sqrt(beta)
                plus=env_char(beta,amp,u,v)
                minus=env_char(beta,amp,u,-v)
                good,bad=(minus,plus) if amp else (plus,minus)
                for seed in (mp.mpf(1)/3,mp.mpf(1),mp.mpc(2,1),mp.mpc('0.4','-0.7')):
                    t=(seed+gamma)/beta
                    damp=mp.exp(-seed*r2/(4*beta))
                    goal=inp*mp.exp(-t*r2/4)
                    errors.append((abs(good-inp*mp.exp(-gamma*r2/(4*beta))),
                                   abs(good*damp-goal),abs(bad*damp-goal)))
        maxima=[max(row) for row in zip(*errors)]
        assert max(maxima[:2])<mp.mpf('1e-32') and maxima[2]>mp.mpf('0.1')
        say("amp" if amp else "loss",len(errors),"raw, seed, wrong momentum",
            *[mp.nstr(x,8) for x in maxima])

# -------- Compact packet moments --------
def times(f,g):
    h=Counter()
    for (i,j,k),a in f.items():
        for (u,v,w),b in g.items():
            h[i+u,j+v,k+w]+=a*b
    return h


def combine(*terms):
    h=Counter()
    for factor,f in terms:
        for key,x in f.items():
            h[key]+=factor*x
    return h


def packet_deriv(f):
    # Coefficients of t^i X^j (1-t^2)^(-k), exponential factored out.
    out=Counter()
    for (i,j,k),x in f.items():
        if i:
            out[i-1,j,k]+=i*x
        if k:
            out[i+1,j,k+1]+=2*k*x
        out[i+1,j,k+2]-=mp.mpf(6)/5*x
    return out


@lru_cache(None)
def basis_int(i,k,dps):
    # Exact integral using Tricomi U, independently checked by Gauss quadrature.
    t=mp.mpf(6)/5
    alpha=mp.mpf(i+1)/2
    val=mp.exp(-t)*mp.gamma(alpha)*mp.hyperu(alpha,k,t)
    z,w=gauss(320)
    ref=w @ (z**i*(1-z*z)**(-k)*np.exp(-1.2/(1-z*z)))
    assert abs(ref/float(val)-1)<2e-11
    return val


def bump_moments(r,verbose=False):
    v={(0,0,0):mp.mpf(1),(2,0,0):-mp.mpf(3)/5}
    deriv=[v]
    for _ in range(3):
        deriv.append(packet_deriv(deriv[-1]))
    mu=[mp.mpf(1)]
    def integ(f):
        return mp.fsum(c*basis_int(i,k,mp.mp.dps)*mu[j//2] for (i,j,k),c in f.items()
                       if i%2==0 and j%2==0)
    norm2=integ(times(v,v))
    for j in range(1,4):
        mu.append(integ(times(deriv[j],deriv[j]))/norm2/r**(2*j))
    V={(0,0,0):-1,(2,0,0):r*r,(1,1,0):2*r,(0,2,0):1}
    g=combine((mp.mpf('.5'),times(V,v)),(-1/(2*r*r),deriv[2]))
    dg=packet_deriv(g)
    n1=integ(times(v,g))/norm2
    n2=integ(times(g,g))/norm2
    n3=(integ(times(dg,dg))/r**2+integ(times(V,times(g,g))))/(2*norm2)
    independent=mu[1]+r*r*integ(times({(2,0,0):1},times(v,v)))/(2*norm2)-mp.mpf('.5')
    assert abs(independent/n1-1)<mp.mpf('1e-42')
    assert mu[1]*r*r<3 and n1**2<n2 and n2*n2<n3*n1
    if verbose:
        say("smooth r, norm^2, gradient^2 dimensionless, N1,N2,N3",
            *[mp.nstr(x,25) for x in (r,norm2,mu[1]*r*r,n1,n2,n3)])
    return n1,n2,n3


@lru_cache(None)
def energy_target(smooth):
    with mp.workdps(255):
        r=mp.sqrt(mp.pi)/12
        return bump_moments(r)[0] if smooth else cosine_mean(r)


def moment_audit():
    r=mp.sqrt(mp.pi)/12
    say("cosine mean",mp.nstr(cosine_mean(r),30),"N2,N3 infinite (derivative jumps)")
    bump_moments(r,True)
    bump_moments(1/(12*mp.sqrt(3)),True)


# -------- (9) versus (10) and (11) --------
def pair_integral(c1,c2,freq,r,sm,nodes):
    # Integral of u(x-c1)u(x-c2) exp(i freq x).
    width=r-abs(c1-c2)/2
    if width<=0:
        return 0j
    z,w=gauss(nodes)
    x=(c1+c2)/2+width*z
    return (width/(r*norm(sm)**2))*np.dot(
        w*raw((x-c1)/r,sm)*raw((x-c2)/r,sm),np.exp(1j*freq*x))


def allowed_indices(x,h,r):
    return range(math.ceil((x-2*r)/h),math.floor((x+2*r)/h)+1)


def poisson_audit(q,sm):
    Q=2*q
    h=np.sqrt(2*np.pi/Q)
    L=H if q==1 else 1/np.sqrt(3.)
    r=L/12
    R=3*L/8
    B=0 if q==1 else 64
    idx=np.arange(Q)
    phase=np.exp(2j*np.pi*(((idx//2)*(idx%2+idx//2)*B)%q)/q)/np.sqrt(q)
    code=phase[:,None]*I2[idx%2]
    assert mag(code.conj().T@code-I2)<1e-13
    d2=min([q*q]+[k*k+min((B*k)%q,(-B*k)%q)**2 for k in range(1,q)])
    assert d2*h*h>=L**2-1e-14 and 2*R+2*np.sqrt(2)*r<L
    if q>1:
        assert h<2*r
    @lru_cache(None)
    def compressed(k,l):
        Z=np.exp(2j*np.pi*((l*idx)%Q)/Q)
        v=code[(idx+k)%Q].conj().T @ (Z[:,None]*code)
        assert abs(mag(v)-float((l-B*k)%q==0))<5e-13
        return v
    maxj=(2048 if sm else 160000) if q==1 else (410000 if sm else 800000)
    # Positive envelope samples. Both +/- teeth are included in each sum.
    limit=maxj+math.ceil(3*H/h)+2
    f=np.empty(limit+1)
    for s in range(0,limit+1,4096):
        vals=h*np.arange(s,min(s+4096,limit+1))
        f[s:s+len(vals)]=fourier(vals,r,sm,384)
    pts=[(0.,0.),(.37*r,-.42*r),(-.91*r,.71*r),(.17*r,1.45*r),
         (-1.85*r,.23*r),(1.7*r,1.91*r),(2.01*r,0.)]
    pts.extend((2*R*np.cos(x),2*R*np.sin(x)) for x in np.arange(8)*np.pi/4)
    pts.extend((R*np.cos(x),R*np.sin(x)) for x in (.19,1.33,3.75))
    if q==1:
        outside=[(H,0),(0,H),(H+.3*r,-H+.28*r),(-H+.34*r,.56*r)]
    else:
        outside=[(h,64*h),(64*h,3*h),(h+.35*r,64*h-.48*r),(-64*h+.24*r,-3*h+.33*r)]
    j=np.arange(-maxj,maxj+1)
    right=phase[j%Q]*f[abs(j)]
    peaks=dict(gram=0.,scalar=0.,zero=0.,outside=0.,KL=0.,change=0.)
    min_nonzero=1.
    for a,b in pts+outside:
        direct=np.zeros((2,2),complex)
        coarse=direct.copy()
        series=direct.copy()
        carrier=right*np.exp(1j*(b*h)*j)
        for k in allowed_indices(a,h,r):
            # (9), bra index j+k. Coarse and fine centered sample windows.
            u=pair_integral(h*k,a,b,r,sm,176)
            values=(h*Q*u)*carrier*(np.conj(phase[(j+k)%Q])*f[abs(j+k)])
            for bit in (0,1):
                row=(bit+k)%2
                direct[row,bit]+=np.sum(values[bit::2])
                coarse[row,bit]+=np.sum(values[maxj//2+bit:3*maxj//2+1:2])
            # (10), independent quadrature and frequency-domain integral C.
            u2=pair_integral(h*k,a,b,r,sm,256)
            for l in allowed_indices(b,h,r):
                coeff=pair_integral(0,b-h*l,-h*k,r,sm,256)
                series+=compressed(k,l)*u2*coeff
        if np.hypot(a,b)<=2*R+1e-14:
            target=pair_integral(0,a,b,r,sm,224)*pair_integral(0,b,0,r,sm,224)*I2
            assert mag(target-series)<2e-13
            peaks["KL"]=max(peaks["KL"],mag(direct-target))
            label="gram" if a==b==0 else ("scalar" if mag(target)>1.e-15 else "zero")
            if label=="gram":
                assert mag(series-I2)<2e-13
        else:
            label="outside"
            min_nonzero=min(min_nonzero,mag(series))
            assert mag(series-np.trace(series)*I2/2)>.1
        peaks[label]=max(peaks[label],mag(direct-series))
        peaks["change"]=max(peaks["change"],mag(direct-coarse))
    say("Poisson q, smooth, 2r/h, shortest^2/h^2, J, exterior_min",q,sm,
        2*r/h,d2,maxj,min_nonzero,{k:float("%.4g"%v) for k,v in peaks.items()})
    tol=3.e-12 if sm or q==1 else 2.e-8
    assert max(peaks.values())<tol


def poisson_all():
    for args in ((1,False),(1,True),(4093,True),(4093,False)):
        poisson_audit(*args)


# -------- Sections 5.1 and 5.3 (5.2 in inverse_audit) --------
def energy_audit():
    worst=F(0)
    count=0
    for m in range(1,65):
        for k in [2**m+1,3**m-1]+[D**m for D in (2,3,12,31,32,63,64,65,255,512)]:
            lo,hi=0,10*m
            while hi-lo>1:
                mid=(hi+lo)//2
                if (64*mid)**m<=m**m*k:
                    lo=mid
                else:
                    hi=mid
            assert (64*lo)**m<=m**m*k<(64*(lo+1))**m
            ratio=F(comb(lo+m,m),k)
            assert ratio<=F(3,5)**m
            worst=max(worst,ratio)
            count+=1
    constant=(mp.sqrt(mp.mpf('.9'))-mp.sqrt(mp.mpf('.6')))**2/64
    z=mp.mpf(1)/32
    worst_entropy=mp.exp((1+z)*mp.log1p(z)-z*mp.log(z))/2
    assert worst_entropy<mp.mpf(3)/5
    say("energy grid, max L/K, exp(g)/D max, E/(mD) bound",
        count,worst,mp.nstr(worst_entropy,20),mp.nstr(constant,20))


def strip_audit():
    worst=0
    count=0
    for x,y in product((0,mp.pi/6,mp.pi/2,-3,mp.mpf('1.7')),
                       (0,mp.mpf('0.01'),mp.mpf('-0.31'),mp.mpf('1.2'))):
        w=mp.mpc(x,y)
        s,c=mp.sin(w),mp.cos(w)
        for j in (0,1,2,3,7,11,32,64,125):
            target=mp.cosh(2*y)**j
            vec=[mp.sqrt(comb(j,k))*s**(j-k)*c**k for k in range(j+1)]
            val=mp.fsum(abs(t)**2 for t in vec)
            # Analytic continuation of trace is bilinear, not sesquilinear.
            analytic=mp.fsum(t*t for t in vec)
            worst=max(worst,abs(val/target-1),abs(analytic-1)/target)
            count+=1
    assert worst<mp.mpf('1e-58')
    say("beam-splitter tests, scaled error",count,mp.nstr(worst,8))
    for exp_lam,M in ((2,2),(3,8),(5,10),(20,3)):
        a0=mp.acosh(exp_lam)/2
        c=mp.pi/(4*a0)
        u=mp.tanh(c*mp.pi/2)
        n=int(mp.ceil(mp.log(8*M)/(-mp.log(u))))
        assert 2*M*u**n<=mp.mpf('.25')<2*M*u**(n-1)
        assert mp.cosh(2*mp.mpf('.99')*a0)<exp_lam
        for x in (-5,0,2):
            assert abs(abs(mp.tanh(c*(x+1j*a0)))-1)<mp.mpf('1e-58')
        for p0 in ('.001','.01','.2','.999'):
            with mp.workdps(100+4*n):
                p=mp.mpf(p0)
                a=mp.tanh(c*mp.sqrt(p))
                assert 0<mp.sqrt(p)*mp.tanh(c)<=a<u<1
                nodes=[a*j/n for j in range(n+1)]
                bprod=mp.fprod((u-z)/(1-u*z) for z in nodes)
                assert 0<bprod<=u**(n+1) and 2*M*u**(n+1)<=mp.mpf('.25')
                # z=-1 maximizes every |L_j(z)| simultaneously on the disk.
                leb=inter=0
                test=lambda w:1/(2-w)
                for j,z in enumerate(nodes):
                    den=(-1)**(n-j)*(a/n)**n*factorial(j)*factorial(n-j)
                    leb+=mp.fprod(1+v for i,v in enumerate(nodes) if j!=i)/abs(den)
                    inter+=test(z)*mp.fprod(u-v for i,v in enumerate(nodes) if j!=i)/den
                bound=(4*mp.e/a)**n
                assert leb<=(4*n/a)**n/factorial(n)<=bound
                exact=mp.fprod((u-z)/(2-z) for z in nodes)/(2-u)
                assert abs((test(u)-inter)/exact-1)<mp.mpf('1e-45')
                assert exact<=(1+leb)*bprod
                eps=(mp.tanh(c)/(4*mp.e))**(2*n)*p**n/1024
                assert 4*mp.sqrt(eps)*bound<=mp.mpf('0.125')
                if p0=='.01':
                    say("exp(lambda),M,n,a0,c,u*,Bprod/u*^(n+1),Leb/bound,log10(Eq13)",
                        exp_lam,M,n,*[mp.nstr(x,12) for x in
                                      (a0,c,u,bprod/u**(n+1),leb/bound,mp.log10(eps))])


def algebra():
    for q in (3,11):
        plane_audit(q)
    pauli_audit()
    seed_audit()
    env_audit()
    energy_audit()
    inverse_audit()
    strip_audit()

# -------- Infinite comb: complementary characteristic-function bounds --------
def sobolev_upper(n,p):
    # Conservative trace norm bound for the traceless reference part A.
    # Weyl Parseval for (N+1)A, no input Fock cut. See proofs/main.md §10.5.
    lam=1-p
    g=5*mp.sqrt(mp.pi)/6
    r0=g/mp.sqrt(p)
    B=mp.sqrt(p*(2*n+1))
    poly=[2*B*B+lam+1,(2+mp.sqrt(2))*B,mp.mpf('0.75')+1/mp.sqrt(2)]
    start=lam*r0*r0/2
    rad=[(2/lam)**(1+mp.mpf(j)/2)*mp.gammainc(1+mp.mpf(j)/2,start,mp.inf)/2
         for j in range(5)]
    val=sum(x*y*rad[i+j] for i,x in enumerate(poly) for j,y in enumerate(poly))
    return mp.pi*mp.sqrt(val)/(2*mp.sqrt(6))


def flagged_lower(t,p0):
    """Single heralded-loss contribution to a lower bound on infidelity for
    ANY recovery. Only nearest lattice points retained, with a tail allowance.
    No matrix square root or Fock projection. p=.001,.002 only.
    """
    with mp.workdps(220):
        p=mp.mpf(str(p0))
        q2=mp.exp(-2*t)
        s=1-(1-p)*q2
        r=p*q2/s
        beta=mp.pi*(1-p)*q2/(4*s)
        x=mp.pi/(2*s)
        u=mp.exp(-beta)
        # T_j and G lie in span(I, X+Z). For each eigenvalue the discarded
        # square-shell tails are below 5 u^4 in numerator and denominator.
        assert u<mp.mpf('.001')
        g=2*mp.sqrt(2)*mp.exp(-mp.pi*mp.coth(t)/4)
        prev,curr=0,mp.exp(-x/2)
        score=[]
        for j in range(96):
            b=2*mp.sqrt(2)*u*curr
            plus,minus=(1+b)/(1+g),(1-b)/(1-g)
            diff=max(0,abs(plus-minus)-24*u**4)
            upper=max(plus,minus)+12*u**4
            score.append((1-r)*r**j*diff**2/(16*upper))
            prev,curr=curr,((2*j+1-x)*curr-j*prev)/(j+1)
        return max(score),score.index(max(score))


def comb_bounds(sm=False):
    r=mp.sqrt(mp.pi)/12
    mean=energy_target(sm)
    h=mp.sqrt(mp.pi)
    t,split,_=gkp_match(mean)
    with mp.workdps(180):
        lead=(mp.sqrt(mean+split/2)-mp.sqrt(mean-split/2))**2/4
        say("GKP epsilon/p limit",mp.nstr(lead,14))
    say("infinite comb smooth",sm,"log10 of witness lower, Sobolev upper, best upper")
    # Each individual shift is a valid witness. Search over gaps inside
    # [h-2r,h] and re-evaluate the selected one by high-precision quadrature.
    cc=float(pair_integral(0,0,H,RADIUS,sm,240).real)
    gaps=np.geomspace(.001,2,300)
    overlaps=np.array([pair_integral(0,(2-z)*RADIUS,0,RADIUS,sm,240).real for z in gaps])
    costs=2*np.log(np.maximum(overlaps,1e-280)*cc/2)
    with mp.workdps(45):
        def bump(z):
            if abs(z)>=1:
                return mp.mpf(0)
            if sm:
                return (1-3*z*z/5)*mp.exp(-mp.mpf('.6')/(1-z*z))
            return mp.cos(mp.pi*z/2)
        def integral(f):
            return 2*mp.quad(f,[0,.5,.9,1])
        mass=integral(lambda z:bump(z)**2)
        factor=integral(lambda z:bump(z)**2*mp.cos(h*r*z))/mass
        assert abs(factor-cc)<1e-12
        for p0 in GRID:
            p=mp.mpf(str(p0))
            v=p/(1-p)
            best=int(np.argmax(costs-(H-(2-gaps)*RADIUS)**2/(2*float(v))))
            delta=mp.mpf(float(gaps[best]))/2
            a=h-2*r*(1-delta)
            overlap=delta*integral(lambda z:bump(delta*z+1-delta)*bump(delta*z-1+delta))/mass
            assert abs(overlap-float(overlaps[best]))<2e-12
            low=(factor*overlap/2)**2*mp.exp(-a*a/(2*v))
            sob=sobolev_upper(mean,p)
            upper=min(1,2*mp.exp(-25*mp.pi/(288*v)),sob)
            assert 0<low<upper
            say(p0,*[mp.nstr(mp.log10(x),10) for x in (low,sob,upper)])
            if p0 in (.001,.002):
                lower,j=flagged_lower(t,p0)
                assert lower>upper
                say("GKP flagged-loss lower, j",mp.nstr(lower,14),j)


# -------- Damped A2 / general SL(2,R) Fock vs Bargmann & unconstrained exponent --------
def _a2_invroot(a):
    vals, u = np.linalg.eigh(a)
    assert vals[0] > 0
    return (u / np.sqrt(vals)) @ u.conj().T


def _a2_S_matrix(shape):
    d, kappa, theta = shape
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[c, -s], [s, c]]) @ np.array([[d, d*kappa], [0., 1/d]])


def _a2_fock_columns(shape, t, N):
    d, kappa, theta = shape
    spacing = H / d
    tail = math.sqrt(100 / math.tanh(t))
    K = math.ceil(tail / spacing)
    ell = np.arange(K + 1)
    x = ell * spacing
    turns = (round(kappa * 100) * ell**2) % 400
    assert abs(kappa - round(kappa * 100) / 100) < 1.e-15
    chirp = np.exp(-1j * math.pi * turns / 200) / math.sqrt(2 * d)
    chirp[1:] *= 2
    comb = chirp[:, None] * np.column_stack((np.ones(K + 1), (-1.)**ell))
    log_h0 = -0.25 * math.log(math.pi) - 0.5 * x**2
    scale = np.floor(log_h0 / math.log(2)).astype(np.int32)
    curr = np.exp(log_h0 - scale * math.log(2))
    prev = np.zeros_like(x)
    psi = np.zeros((N, 2), dtype=complex)
    for n in range(N):
        if n % 2 == 0:
            multiplier = ((-1)**(n // 2)) * np.exp((-t + 1j * theta) * n)
            psi[n] = multiplier * (np.ldexp(curr, scale) @ comb)
        nxt = math.sqrt(2 / (n + 1)) * x * curr - math.sqrt(n / (n + 1)) * prev
        prev, curr = curr, nxt
        if n % 16 == 15:
            shift = np.frexp(np.maximum(np.abs(prev), np.abs(curr)))[1]
            prev, curr = np.ldexp(prev, -shift), np.ldexp(curr, -shift)
            scale += shift
    return psi, K


def _a2_direct_loss(V, p, J):
    N = len(V)
    B = np.zeros((N, J, 2), complex)
    n = np.arange(N)
    amp = np.exp((0.5 * math.log1p(-p)) * n)
    for j in range(J):
        if j:
            amp = amp[:-1] * np.sqrt(p * (n[:N-j] + j) / j)
        B[:N-j, j, :] = amp[:, None] * V[j:]
    M = np.zeros((J, 2, J, 2), complex)
    for parity in (0, 1):
        b = B[parity::2, parity::2].copy()
        flat = b.reshape(len(b), -1)
        block = M[parity::2, :, parity::2, :]
        block[:] = (flat.conj().T @ flat).reshape(block.shape)
    return M.reshape(2 * J, 2 * J)


def _a2_points(shape, width, cutoff=52.):
    S = _a2_S_matrix(shape)
    sigma_min = np.linalg.svd(S, compute_uv=False)[-1]
    R = math.ceil(math.sqrt(2 * cutoff / width) / (H * sigma_min))
    for k in range(-R, R + 1):
        for ell in range(-R, R + 1):
            x, y = H * (S @ np.array([k, ell]))
            alpha = complex(x, y) / math.sqrt(2)
            exponent = width * abs(alpha)**2
            if exponent <= cutoff:
                W = np.zeros((2, 2), complex)
                for nu in range(2):
                    W[(nu+k) % 2, nu] = (-1j)**((ell * (2*nu + k)) % 4)
                yield k, ell, W, alpha, math.exp(-exponent)


def _a2_disp(z, J):
    if z == 0:
        return np.eye(J, dtype=complex)
    i, j = np.tril_indices(J)
    delta = i - j
    x = abs(z)**2
    m0 = (np.exp((sp.gammaln(j+1)-sp.gammaln(i+1)-x+delta*math.log(x))/2)
          * sp.eval_genlaguerre(j, delta, x))
    u = z / abs(z)
    D = np.empty((J, J), complex)
    D[i, j] = m0 * u**delta
    D[j, i] = m0 * (-u.conjugate())**delta
    assert np.isfinite(D).all() and mag(D) <= 1.0000001
    return D


def _a2_analytic(shape, t, p, J):
    a = math.exp(-2*t)
    s = 1 - (1-p)*a
    r = p*a/s
    G = np.zeros((2, 2), complex)
    for _, _, W, _, weight in _a2_points(shape, 0.5 / math.tanh(t)):
        G += weight * W.T
    Gamma = G / (2*H*(-math.expm1(-2*t)))
    G0 = _a2_invroot(G)
    core = np.zeros((2*J, 2*J), complex)
    for k, ell, W, alpha, weight in _a2_points(shape, (1-p)*a/(2*s)):
        if k < 0 or (k == 0 and ell < 0):
            continue
        D = _a2_disp(alpha/math.sqrt(s), J)
        if k or ell:
            D = D + D.conj().T
        core += weight * np.kron(D.T, G0 @ W.T @ G0)
    diag = np.repeat(math.sqrt(1-r) * r**(np.arange(J)/2), 2)
    return Gamma, diag[:, None] * core * diag[None, :], core, diag


def _a2_tail(lattice, u):
    if lattice == "A2":
        return 6*u + 6*u**3*(2-u**3)/(1-u**3)**2
    a0 = 2*u/(1-u**3)
    return a0*(2+a0)


def a2_audit():
    dhex = math.sqrt(2 / math.sqrt(3))
    HEX, SQ, GEN = (dhex, 0.5, 0.), (1., 0., 0.), (0.89, -0.31, 0.37)
    X2 = I2[::-1].copy()
    max_g = max_m = max_hs = max_w = 0.
    for name, shape, p, t, full, control in (
        ("A2", HEX, .5, .25, True, True),
        ("A2", HEX, .4, .16, False, True),
        ("A2", HEX, .3, .09, False, False),
        ("A2", HEX, .2, .04, False, False),
        ("A2", HEX, .1, .01, False, False),
        ("square", SQ, .4, .16, False, True),
        ("generic", GEN, .37, .23, False, True),
    ):
        r = p * math.exp(-2*t) / (1-(1-p)*math.exp(-2*t))
        N = math.ceil(48/t)
        J = N if full else min(N, math.ceil(-72 / math.log(r)))
        psi, _ = _a2_fock_columns(shape, t, N)
        gram = psi.conj().T @ psi
        V = psi @ _a2_invroot(gram)
        M = _a2_direct_loss(V, p, J)
        ga, ma, core, diag = _a2_analytic(shape, t, p, J)
        eg, em, ehs = mag(gram-ga), mag(M-ma), float(np.linalg.norm(M-ma))
        assert max(mag(V.conj().T @ V - I2), eg, em, ehs, abs(np.trace(M)-2)) < 1.e-10
        max_g, max_m, max_hs = max(max_g, eg), max(max_m, em), max(max_hs, ehs)
        if control:
            m4 = ma.reshape(J, 2, J, 2)
            misses = [mag(M-m4.swapaxes(1, 3).reshape(ma.shape)),
                      mag(M-m4.swapaxes(0, 2).reshape(ma.shape)), mag(M-ma.T)]
            if shape == HEX:
                assert min(misses) > 1.e-4
                if full:
                    # 4th control: omit W_u^T inside G0 W_u^T G0 (keep D^T and G unchanged)
                    a0 = math.exp(-2*t)
                    s0 = 1 - (1-p)*a0
                    G_ref = ga * (2*H*(-math.expm1(-2*t)))
                    G0_ref = _a2_invroot(G_ref)
                    c_noWt = np.zeros((2*J, 2*J), complex)
                    for k0, l0, W0, al0, wt0 in _a2_points(shape, (1-p)*a0/(2*s0)):
                        if k0 < 0 or (k0 == 0 and l0 < 0):
                            continue
                        D0 = _a2_disp(al0/math.sqrt(s0), J)
                        if k0 or l0:
                            D0 = D0 + D0.conj().T
                        c_noWt += wt0 * np.kron(D0.T, G0_ref @ W0 @ G0_ref)
                    m_noWt = diag[:, None] * c_noWt * diag[None, :]
                    miss_noWt = mag(M - m_noWt)
                    assert miss_noWt > 0.3
                    say(f"A2 transpose-omission controls (p={p}, t={t}): "
                        f"logical={misses[0]:.3f} fock={misses[1]:.3f} both={misses[2]:.3f} no_WT={miss_noWt:.3f}")
            if shape == SQ:
                assert misses[-1] < 1.e-10
        # Recovery check on finite section
        w, U = np.linalg.eigh(core)
        assert w[0] >= -1.e-11
        w = np.maximum(w, 0.)
        C = ((U * np.sqrt(w)) @ U.conj().T) * diag[None, :]
        blocks = C.reshape(J, 2, J, 2)
        traces = np.trace(blocks, axis1=1, axis2=3)
        perp = C - np.kron(traces / 2, I2)
        err = np.linalg.norm(perp)**2 / 2
        assert err <= np.linalg.norm(C - np.diag(diag))**2 / 2 + 1.e-16
        assert mag(C.conj().T @ C - ma) < 1.e-10
        # Witness observable check
        x0, y0 = H * _a2_S_matrix(shape)[:, 0]
        alpha0 = complex(x0, y0) / math.sqrt(2)
        ch, sh = math.cosh(t), math.sinh(t)
        z0 = -ch * alpha0 / math.sqrt(p)
        Yz = np.einsum("jk,jakb->ab", _a2_disp(z0, J), M.reshape(J, 2, J, 2))
        Lam = (abs(alpha0)**2/2) * ((1-p)/p*ch**2 + sh*ch)
        G1 = np.zeros((2, 2), complex)
        for _, ell, W, _, weight in _a2_points(shape, 0.5 / math.tanh(t)):
            G1 += weight * (-1j)**(ell % 4) * (W.T @ X2)
        G0 = _a2_invroot(ga * (2*H*(-math.expm1(-2*t))))
        ew = mag(Yz - math.exp(-Lam) * (G0 @ G1 @ G0))
        assert ew < 1.e-10
        max_w = max(max_w, ew)
    say(f"A2/SL2R Fock vs Bargmann (7 cases): max |Gamma|={max_g:.3e} |M|={max_m:.3e} HS={max_hs:.3e} witness={max_w:.3e}")
    # Infinite-code optimal recovery interval convergence at t = p^2
    with mp.workdps(100):
        mp.iv.dps = 65
        for lattice in ("A2", "square"):
            target = mp.iv.pi/mp.iv.sqrt(3) if lattice == "A2" else mp.iv.pi/2
            prior = 1
            for ps in ("0.1", "0.01", "1e-4", "1e-8", "1e-12"):
                p = mp.iv.mpf(ps)
                t = p*p
                a = mp.iv.exp(-2*t)
                v = p/(1-p)
                s = 1-(1-p)*a
                L2 = 2*mp.iv.pi/mp.iv.sqrt(3) if lattice == "A2" else mp.iv.pi
                gamma = (L2/4)*(1+a)/(1-a)
                beta = (L2/4)*(1-p)*a/s
                g, b = _a2_tail(lattice, mp.iv.exp(-gamma)), _a2_tail(lattice, mp.iv.exp(-beta))
                D = (b+g)/(1-g)
                assert g < mp.iv.mpf(1)/3 and D < 1
                lo = 2*v*(mp.iv.log(1+mp.iv.sqrt(1-D))-mp.iv.log(D))
                ch = (mp.iv.exp(t)+mp.iv.exp(-t))/2
                sh = (mp.iv.exp(t)-mp.iv.exp(-t))/2
                Lam = L2/4*(ch**2/v+sh*ch)
                hi = 2*v*(Lam+mp.iv.log(2)-mp.iv.log((1-3*g)/(1-g)))
                assert lo < target and target < hi and hi-lo < prior
                prior = hi-lo
            def _outward(val, upper):
                fac = 10**12
                k = int(mp.ceil(mp.mpf(val.b)*fac)) if upper else int(mp.floor(mp.mpf(val.a)*fac))
                s_out = f"{k//fac}.{k%fac:012d}"
                assert (mp.iv.mpf(s_out) > val) if upper else (mp.iv.mpf(s_out) < val)
                return s_out
            say(f"infinite-code t=p^2 {lattice} at p=1e-12: [{_outward(lo, False)}, {_outward(hi, True)}]")


def _mp_petz_fock_check(v_np, p_str, dps=55):
    """55-digit mpmath verification of finite-Fock Petz infidelity for binary64 SVD cross-check."""
    size = len(v_np)
    p_flt = float(p_str)
    lo, hi = 0, size
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if sp.bdtrc(mid - 1, size - 1, p_flt) < 1e-42:
            hi = mid
        else:
            lo = mid
    lim = hi
    logfac_f = sp.gammaln(np.arange(size) + 1.0)
    lp_f, lq_f = math.log(p_flt), math.log1p(-p_flt)
    with mp.workdps(dps):
        p = mp.mpf(p_str)
        q = 1 - p
        v0 = [mp.mpf(float(v_np[2*m, 0])) for m in range(size // 2)]
        v1 = [mp.mpf(float(v_np[2*m, 1])) for m in range(size // 2)]
        g00 = mp.fsum(x*x for x in v0)
        g11 = mp.fsum(x*x for x in v1)
        g01 = mp.fsum(x*y for x, y in zip(v0, v1))
        ev, evec = mp.eigh(mp.matrix([[g00, g01], [g01, g11]]))
        Ginv = evec * mp.diag([1/mp.sqrt(ev[0]), 1/mp.sqrt(ev[1])]) * evec.T
        a00, a01, a10, a11 = Ginv[0, 0], Ginv[0, 1], Ginv[1, 0], Ginv[1, 1]
        u0 = [a00*x + a10*y for x, y in zip(v0, v1)]
        u1 = [a01*x + a11*y for x, y in zip(v0, v1)]
        logfac = [mp.mpf(0)] * size
        for i in range(1, size):
            logfac[i] = logfac[i - 1] + mp.log(i)
        lp, lq = mp.log(p), mp.log(q)
        total_inf = mp.mpf(0)
        for par in (0, 1):
            ks = list(range(par, lim, 2))
            nk = len(ks)
            dim = 2 * nk
            M = mp.zeros(dim, dim)
            for j in range(par, size, 2):
                row_idx, row_v0, row_v1 = [], [], []
                for ik, k in enumerate(ks):
                    n = j + k
                    if n >= size:
                        break
                    # Fast float pre-screen before touching mpmath
                    if 0.5 * (logfac_f[n] - logfac_f[j] - logfac_f[k] + j*lq_f + k*lp_f) < -80.0:
                        continue
                    w = mp.exp(0.5 * (logfac[n] - logfac[j] - logfac[k] + j*lq + k*lp))
                    c0, c1 = w * u0[n // 2], w * u1[n // 2]
                    if abs(c0) > mp.mpf('1e-40') or abs(c1) > mp.mpf('1e-40'):
                        row_idx.append(ik)
                        row_v0.append(c0)
                        row_v1.append(c1)
                L = len(row_idx)
                for a in range(L):
                    ia = 2 * row_idx[a]
                    xa0, xa1 = row_v0[a], row_v1[a]
                    for b in range(a, L):
                        ib = 2 * row_idx[b]
                        xb0, xb1 = row_v0[b], row_v1[b]
                        M[ia, ib] += xa0 * xb0
                        M[ia, ib + 1] += xa0 * xb1
                        M[ia + 1, ib] += xa1 * xb0
                        M[ia + 1, ib + 1] += xa1 * xb1
            for r in range(dim):
                for c in range(r):
                    M[r, c] = M[c, r]
            evals, evecs = mp.eigh(M)
            sq = [mp.sqrt(e) if e > 0 else mp.mpf(0) for e in evals]
            S = mp.zeros(dim, dim)
            for r in range(dim):
                for c in range(dim):
                    S[r, c] = mp.fsum(sq[t] * evecs[r, t] * evecs[c, t] for t in range(dim))
            for i in range(nk):
                for j in range(nk):
                    s00, s01 = S[2*i, 2*j], S[2*i, 2*j + 1]
                    s10, s11 = S[2*i + 1, 2*j], S[2*i + 1, 2*j + 1]
                    d = (s00 - s11) / 2
                    total_inf += (2*d*d + s01*s01 + s10*s10) / 2
        return total_inf


def crossover_audit():
    """Finite-Fock truncation crossover across D_f=64..8192, branch decomposition, Delta_N control, and 55-digit check (Appendix C)."""
    global RADIUS
    cuts = (64, 256, 512, 520, 528, 576, 580, 1024, 2048, 4096, 8192)
    default_radius = RADIUS
    ideal = fock_coeffs(max(cuts))
    def spread(v):
        a0, b0 = np.linalg.eigvalsh(v.T @ (np.arange(len(v))[:, None]*v))
        return float(b0 - a0)
    def branch_shares(v, p):
        size = len(v)
        lo, hi = 0, size
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if sp.bdtrc(mid - 1, size - 1, p) < 1e-42:
                hi = mid
            else:
                lo = mid
        lim = hi
        shares = np.zeros(lim)
        for par in (0, 1):
            B = loss_rows(v, p, par, lim)
            js = np.arange(par, lim, 2)
            _, sig, Vt = np.linalg.svd(B, full_matrices=False)
            ns = nonscalar((Vt.T * sig) @ Vt).reshape(len(js), 2, len(js), 2)
            row_n = 0.5 * np.sum(ns**2, axis=(1, 2, 3))
            for idx, j in enumerate(js):
                shares[j] = row_n[idx]
        return shares
    try:
        raw_smooth = None
        for sm, name in ((False, "cosine"), (True, "smooth")):
            mean_fn = (lambda r: bump_moments(r)[0]) if sm else cosine_mean
            width0 = mp.sqrt(mp.pi)/12
            RADIUS = default_radius
            raw = fock_coeffs(max(cuts), sm, 168, 14)
            if sm:
                raw_smooth = raw
            for D in cuts:
                comb = polar(raw[:D])
                ec = energy(comb)
                gauss, _ = tune_fock(ideal[:D], ec)
                assert abs(ec - energy(gauss)) < 2.e-10
                c2 = petz_fock(comb, .002, svd=True)[0]
                g2 = petz_fock(gauss, .002, svd=True)[0]
                # Assert nonmonotone multiple crossings across intermediate cutoffs
                if D in (256, 512, 528, 580):
                    assert c2 < g2
                if D in (520, 576):
                    assert g2 < c2
                if D == 1024:
                    assert c2 > 700*g2 and g2 >= 1.e-24
                q_str = f"{g2/c2:.3e}" if min(c2, g2) >= 1.e-24 else "---"
                g_str = f"{g2:.3e}" if g2 >= 1.e-24 else "---"
                say(f"crossover {name:6s} Df={D:4d} mean={ec:7.3f} dN={spread(comb):.4f} C.002={c2:.3e} G.002={g_str} q.002={q_str}")
            # Low-energy adjusted controls at E=10, 20 for Df=256, 1024
            def pt(r): return r**4, (mean_fn(r)+mp.mpf(".5"))*r**2
            x0, y0 = pt(width0)
            x1, y1 = pt(mp.mpf(".5"))
            B0 = (y1-y0)/(x1-x0)
            A0 = y0 - B0*x0
            for target in (mp.mpf(10), mp.mpf(20)):
                C0 = target + mp.mpf(".5")
                w0 = mp.sqrt(2*A0/(C0+mp.sqrt(C0**2-4*A0*B0)))
                assert abs(mean_fn(w0)-target) < mp.mpf("1e-45")
                RADIUS = float(w0)
                raw_low = fock_coeffs(1024, sm, 168, 14)
                for D in (256, 1024):
                    comb_adj, b_slope = energy_control(raw_low[:D], float(target))
                    gauss_adj, _ = tune_fock(ideal[:D], float(target))
                    assert abs(energy(comb_adj)-energy(gauss_adj)) < 2.e-10
                    c2 = petz_fock(comb_adj, .002, svd=True)[0]
                    g2 = petz_fock(gauss_adj, .002, svd=True)[0]
                    assert g2 < c2 and g2 >= 1.e-24
                    say(f"low-E adj {name:6s} E={int(target):2d} Df={D:4d} b={b_slope:.6f} C.002={c2:.3e} G.002={g2:.3e} q.002={g2/c2:.3e}")
        # Per-loss-branch Petz decomposition at Df=2048, 4096 (smooth comb, p=0.002)
        for D, exp_peak in ((2048, 6), (4096, 10)):
            comb = polar(raw_smooth[:D])
            eps_tot = petz_fock(comb, .002, svd=True)[0]
            sh = branch_shares(comb, .002)
            assert abs(sh.sum() - eps_tot) < 1e-14
            pk = int(np.argmax(sh))
            assert pk == exp_peak
            pct_j1 = 100.0 * sh[1] / eps_tot
            pct_pk = 100.0 * sh[pk] / eps_tot
            pct_6_15 = 100.0 * sh[6:16].sum() / eps_tot
            say(f"branch decomp smooth Df={D} p=0.002: eps={eps_tot:.6e} j=1:{pct_j1:.5f}% peak=j{pk}({pct_pk:.3f}%) j6..15:{pct_6_15:.3f}%")
            if D == 4096:
                assert pct_j1 < 0.005 and pct_6_15 > 90.0
        # Delta_N-elimination perturbation control at Df=4096, p=0.002 (smooth comb)
        comb4 = polar(raw_smooth[:4096])
        n_arr = np.arange(4096, dtype=float)
        H_N = comb4.T @ (n_arr[:, None] * comb4)
        evals, evecs = np.linalg.eigh(H_N)
        n_bar = 0.5 * (evals[0] + evals[1])
        V_p = comb4 @ evecs
        for _ in range(30):
            for k_col in (0, 1):
                v_col = V_p[:, k_col]
                dE = np.sum((n_arr - n_bar) * v_col**2)
                varE = np.sum((n_arr - n_bar)**2 * v_col**2)
                v_col = v_col * (1.0 - (dE / (2.0 * varE)) * (n_arr - n_bar))
                V_p[:, k_col] = v_col / np.linalg.norm(v_col)
            V_p = polar(V_p)
        V_p_orig = V_p @ evecs.T
        HN_fin = V_p_orig.T @ (n_arr[:, None] * V_p_orig)
        dn_res = float(np.max(np.abs(HN_fin - n_bar * np.eye(2))))
        pert_f = float(np.linalg.norm(V_p_orig - comb4))
        eps0 = petz_fock(comb4, .002, svd=True)[0]
        eps1 = petz_fock(V_p_orig, .002, svd=True)[0]
        ret = eps1 / eps0
        assert dn_res < 1e-11 and pert_f < 1e-4 and ret > 0.93
        say(f"Delta_N-zeroed smooth Df=4096: ||V'-V||_F={pert_f:.3e} max|V'NV'-nI|={dn_res:.2e} eps={eps1:.6e} ({100*ret:.3f}% retained)")
        # 55-digit mpmath precision check of Df=4096, p=0.002 GKP values (projected & adjusted)
        ec4 = energy(comb4)
        gauss4_proj, _ = tune_fock(ideal[:4096], ec4)
        g4_proj_svd = petz_fock(gauss4_proj, .002, svd=True)[0]
        g4_proj_mp = _mp_petz_fock_check(gauss4_proj, "0.002", dps=55)
        rel_proj = abs(float(g4_proj_mp) - g4_proj_svd) / float(g4_proj_mp)
        assert rel_proj < 2e-6
        gauss4_adj, _ = tune_fock(ideal[:4096], float(energy_target(True)))
        g4_adj_svd = petz_fock(gauss4_adj, .002, svd=True)[0]
        g4_adj_mp = _mp_petz_fock_check(gauss4_adj, "0.002", dps=55)
        rel_adj = abs(float(g4_adj_mp) - g4_adj_svd) / float(g4_adj_mp)
        assert rel_adj < 2e-6
        say(f"55-digit GKP Df=4096 p=0.002 check: proj={mp.nstr(g4_proj_mp, 8)} (rel={rel_proj:.2e}) adj={mp.nstr(g4_adj_mp, 8)} (rel={rel_adj:.2e})")
    finally:
        RADIUS = default_radius


def main():
    actions={"algebra":algebra,"poisson":poisson_all,"moments":moment_audit,
             "tails":tail_table,"bounds":lambda:[comb_bounds(s) for s in (False,True)],
             "gkp":lambda:[gkp_table(s) for s in (False,True)],"fock":fock_table,
             "a2":a2_audit,"crossover":crossover_audit}
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--section",choices=["all"]+list(actions),default="all")
    section=ap.parse_args().section
    say("Python",sys.version.split()[0],"numpy",np.__version__,"scipy",scipy.__version__,
        "mpmath",mp.__version__,"mp.dps",mp.mp.dps)
    for key,func in actions.items():
        if section in ("all",key):
            say("----",key)
            func()
    say("PASS",section)


if __name__=="__main__":
    main()
