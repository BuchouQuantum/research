"""Check local terms in §7 without the supplied symbolic program or finite-part convention.

Run with python3 -B check_low_moments.py. Requires mpmath.
Use the radial representation with D=4-2e and split at x=1.
Below 1, integrate truncated Bessel series at complex e and Fourier-extract
all nonpositive Laurent coefficients. Above 1, evaluate the regular part at
e=0 by Gaussian quadrature. Compare with the stated Laurent polynomials
and the shifted two-dimensional moments. Purely numerical, no interval bounds.
"""
from mpmath import mp
from math import comb
from collections import defaultdict
mp.dps = 55

def quadrature(order, panels):
    nodes, weights = mp.gauss_quadrature(order, 'legendre')
    for a,b in zip(panels,panels[1:]):
        half = mp.mpf(b-a)/2
        for y,w in zip(nodes,weights):
            yield a+half*(1+y),half*w

def tails(order):
    A,B = defaultdict(mp.mpf),defaultdict(mp.mpf)
    for u,weight in quadrature(order, [0,4,14,36,75,132]):
        x = mp.exp(-u)
        K = 2*mp.besselk(0,2*mp.sqrt(x))
        for n in (4,5):
            v = weight*x*K**n
            for m in range(6):
                A[n,m] += v
                v *= x/(m+1)**2
    for u,weight in quadrature(order, [2,4,9,18,40]):
        x = (u/2)**2
        K = 2*mp.besselk(0,u)
        H = 4*mp.besselk(1,u)/u
        for n in (4,5):
            v = weight*u/2*K**n
            for m in range(6):
                A[n,m] += v
                v *= x/(m+1)**2
            v = weight*u/2*x*H**n
            for m in range(n-1):
                B[n,m] += v
                v *= x/((m+1)*(m+2))
    return A,B

def small_segment(radius, count, deg):
    def multiply(a,b):
        return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(deg+1)]
    def hyp(v,c):
        vals = [c]
        for h in range(1,deg+1):
            vals.append(vals[-1]/(h*(v+h-1)))
        return vals
    def powers(series):
        vals=[[mp.mpf(1)]+[mp.mpf(0)]*deg,series]
        for _ in range(4):
            vals.append(multiply(series,vals[-1]))
        return vals
    vals = defaultdict(mp.mpf)
    for i in range(count//2):
        z = radius*mp.expjpi(mp.mpf(2*i+1)/count)
        a = powers(hyp(z,mp.gamma(1-z)))
        b = powers(hyp(2-z,mp.gamma(z-1)))
        for n in (4,5):
            coeff = hyp(2-z,mp.exp((n-1)*mp.euler*z)/mp.gamma(2-z))
            sums = [mp.mpc(0)]*(n-1)
            for r in range(n+1):
                prod = multiply(a[r],b[n-r])
                exponent = (2-r)+(r-1)*z
                for m in range(n-1):
                    sums[m] += comb(n,r)*sum(c/(exponent+m+h) for h,c in enumerate(prod))
            for m in range(n-1):
                for j in range(n):
                    vals[n,m,j] += 2*mp.re(z**j*coeff[m]*sums[m])/count
    return vals

def expected(A):
    z2,z3,z4 = [mp.zeta(i) for i in (2,3,4)]
    q=lambda a,b:mp.mpf(a)/b
    # Tables indexed by n, pole order (zero denotes finite part), power of t.
    P={4:[[q(113,4)+23*z2/2-2*z3,q(1,12)-z2/2,q(71,216)],
          [q(35,2)+3*z2,q(-3,2),q(1,36)],[q(23,3),q(-1,3)],[2]],
       5:[[q(-790625,5184)-4565*z2/72+140*z3/9-15*z4,
           q(22805,576)+35*z2/8-5*z3/9,q(4975,5184)-5*z2/72,q(71,2304)],
          [q(-58345,864)-70*z2/3+10*z3/3,q(605,96)+5*z2/6,q(-175,864),q(1,576)],
          [q(-4565,144)-5*z2,q(35,16),q(-5,144)], [q(-35,3),q(5,12)], [q(-5,2)]]}
    D={4:[(0,288,[-256,-72,6,1]),(0,144,[320,-336,15,1]),(-1,288,[4096,1280,-672,20,1])],
       5:[(0,17280,[-465,-25060,1260,72,1]),(-1,5760,[27815,-2105,-26440,640,89,1]),
          (-2,17280,[887625,524250,178625,-132600,219,310,3])]}
    # Expand the factored leading coefficient of D_4 independently.
    prod=[1]
    for factor in ([-25,1],[-9,1],[-1,1],[3945,3505,145,1]):
        v=[0]*(len(prod)+len(factor)-1)
        for i,a in enumerate(prod):
            for j,b in enumerate(factor):
                v[i+j]+=a*b
        prod=v
    D[5].append((-2,17280,prod))
    out=defaultdict(mp.mpf)
    for n in (4,5):
        for j,row in enumerate(P[n]):
            for k,c in enumerate(row):
                out[n,k,j]=c
        for k in range(n-1):
            for j,(p,den,nums) in enumerate(D[n]):
                for i,a in enumerate(nums):
                    m=k-(p+i)
                    if m>=0:
                        out[n,k,0] += q(a,den)*m**j*A[n,m]
    return out

if __name__ == '__main__':
    print("mpmath working precision",mp.dps)
    for order,count,deg,radius in [(38,36,36,'0.033'),(56,52,46,'0.041')]:
        print("Gauss order, circle nodes, degree, radius",order,count,deg,radius,flush=True)
        A,tail=tails(order)
        rhs=expected(A)
        lhs=small_segment(mp.mpf(radius),count,deg)
        worst=0
        for n in (4,5):
            for k in range(n-1):
                lhs[n,k,0] += tail[n,k]
                diff = abs(lhs[n,k,0]-rhs[n,k,0])
                pole = max(abs(lhs[n,k,j]-rhs[n,k,j]) for j in range(1,n))
                print("L=%d k=%d finite=%s abs_error=%s pole_max_abs_error=%s"%(
                        n-1,k,mp.nstr(lhs[n,k,0],22),mp.nstr(diff,5),mp.nstr(pole,5)))
                worst=max(worst,diff,pole)
        print("max_abs_error",mp.nstr(worst,5),flush=True)
        assert worst<mp.mpf('1e-19')
