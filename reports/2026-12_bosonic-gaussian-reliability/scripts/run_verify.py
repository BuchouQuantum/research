#!/usr/bin/env python3
"""Exact finite certificates for the manuscript (Appendices D, G, H, I). Python 3.9+.
Run python3 -I -B scripts/run_verify.py. No files, random draws or outside packages.
Only integers, rational numbers and outward rational intervals enter the tests.
The separate high-precision nonlinear and Fock simulations are in scripts/gkp_comparison.py.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod, isqrt
import math

if not __debug__:
    raise RuntimeError("Run without -O. Certificates require assertions.")
fact = factorial

# Polynomials in increasing order, with exact rational coefficients.
def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def mul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            z[i+j]+=x*y
    return z
def power(a,n):
    z=[1]
    for i in range(n): z=mul(a,z)
    return z
def der(a):
    return [i*x for i,x in enumerate(a) if i]
def int0(a,X):
    return sum(F(x,i+1)*X**(i+1) for i,x in enumerate(a))
def hamiltonian(a):
    return add([-x for x in der([0]+der(a))],[0]+mul(a,[F(1,4)]))

def lagcheck(X, coeff, N=45000, k=3, digits=610):
    g=[]
    for j,v in enumerate(coeff):
        poly=[]
        for i in range(j+1):
            term=mul(power([-1,1/X],j-i),power([0,1/X],i))
            poly=add(poly,mul([comb(j+k,i)*comb(j,j-i)],term))
        g=add(g,mul([F(v,10**8)],poly))
    g=mul(g,power([2,-2/X],k))
    for polynomial in (g,der(g),der(der(g))):
        assert sum(c*X**i for i,c in enumerate(polynomial))==0
    h=hamiltonian(g)
    norm=int0(mul(h,h),X)
    d=add(mul([0,-1],der(g)),mul([F(-1,2),F(1,2)],g))
    nd=int0(mul(d,d),X)
    # Differential identity behind the inverse environment seed.
    for p0 in (F(1,1000),F(1,5),F(1,2),F(99,100)):
        a0=(1-p0)/2
        base=[c*p0**j for j,c in enumerate(g)]
        diff=add(der(base),mul([a0],base))
        second=add(der(diff),mul([a0],diff))
        left=add([-c for c in diff],[0]+add([-c for c in second],mul([F(1,4)],base)))
        right=add(mul([p0],h),mul([1-p0],d))
        assert left==[c*p0**j for j,c in enumerate(right)]
    assert len(g)==33 and norm<F(1816,1000)**2 and nd<F(980,1000)**2
    # Taylor remainder at -X/2 bounded by the next absolute term.
    D=10**digits
    J=digits
    while D*(X/2)**(J+1)>factorial(J+1): J+=1
    t=sum((-X/2)**j/factorial(j) for j in range(J+1))
    u=int(D*t)
    E=2
    H=0
    T=N+len(g)
    I=[2*(D-u)]
    v=0
    # Round the Laguerre values down at scale D. Track errors in
    # the first difference and in the value (Appendix D).
    for n in range(T):
        w=(((2*n+1)*X.denominator-X.numerator)*u-n*X.denominator*v)//((n+1)*X.denominator)
        v,u=u,w
        I.append(2*(v-u)-I[-1])
        H=(n*H*X.denominator+X.numerator*E)//((n+1)*X.denominator)+2
        E+=H
    den=math.lcm(*(x.denominator for x in g))
    A=[int(x*den) for x in g]
    B=[0]*(N+1)
    # Multiplication by the independent variable in the Laguerre basis.
    for j,a in enumerate(A):
        for n in range(N+1): B[n]+=a*I[n]
        if j+1<len(g):
            I=[(2*n+1)*I[n]-n*I[n-1]-(n+1)*I[n+1] for n in range(len(I)-1)]
    err=4*(T+1)*E*sum(abs(a)*(4*T+4)**j for j,a in enumerate(A))
    S=D*den
    assert 10**140*err < S
    lb=F(B[0]-sum(map(abs,B[1:]))-(N+1)*err,S)
    resid=norm-F(sum(((2*n+1)*max(0,abs(b)-err))**2 for n,b in enumerate(B)),4*S*S)
    assert lb>F(30252,10**7) and 0 <= resid < N*F(23408,10**7)**2
    assert lb>F(1,1500) and (lb-F(1,1500))**2 > resid/N

    assert J == 610 and D*(X/2)**611 < factorial(611)
    assert N==45000 and T==45033 and len(B)==45001
    assert lb>F(".00302522590") and resid < N*F(".00234070260")**2
    assert lb>F(".00068452330") and (lb-F(".00068452330"))**2>resid/N
    assert B[0]-err > F(".99797477")*S
    print("Laguerre X=2473/1000 N=45000 45001 coefficients |error|<1e-140")
    print("finite gap>0.00302522590 tail<0.00234070260 net>0.00068452330 (>1/1500)")
    return g

X=F(2473,1000)
C=[27560865, 16077128, 12060121, 9435697, 7699387, 6483477, 5599154, 4929894, 4396871, 3947820, 3554892, 3209993, 2911657, 2650254, 2408096, 2176930, 1964273, 1770470, 1580464, 1395567, 1225426, 1056327, 896718, 743703, 599859, 463859, 338371, 226463, 130871, 52260]

def hexagon_polynomials(coeff):
    # sector x in [0,1], y = u/sqrt(3), |u|<=x.
    def product(a,b):
        d={}
        for (i,j),v in a.items():
            for (k,l),w in b.items():
                ij=(i+k,j+l)
                d[ij]=d.get(ij,0)+v*w
        return d
    def gradient(a,s):
        return {(i-(s==0),j-(s==1)):v*(i,j)[s] for (i,j),v in a.items() if (i,j)[s]}
    def integral(a):
        return sum(F(2*v, (j+1)*(i+j+2)) for (i,j),v in a.items() if j%2==0)
    def sq(a):
        return product(a,a)
    B={(0,0):1,(2,0):-1}
    for sign in (1,-1):
        B=product(B,{(0,0):4,(2,0):-1,(1,1):2*sign,(0,2):-1})
    R={(2,0):1,(0,2):F(1,3)}
    P={}
    for w in coeff[::-1]:
        P=product(P,R)
        P[0,0]=w
    f=product(P,B)
    den=integral(sq(f))
    J=(integral(sq(gradient(f,0)))+3*integral(sq(gradient(f,1))))/den
    V=integral(product(sq(f),R))/den
    return J,V


# Outward rounding after each operation to multiples of 10^-60.
SCALE=10**60
class Iv:
    def __init__(self,a,b=None):
        if isinstance(a,Iv):
            self.lo,self.hi=a.lo,a.hi
            return
        if b is None: b=a
        assert not isinstance(a,float) and not isinstance(b,float)
        self.lo=F(math.floor(F(a)*SCALE),SCALE)
        self.hi=F(math.ceil(F(b)*SCALE),SCALE)
        assert self.lo<=self.hi
    def __add__(self,b):
        b=Iv(b)
        return Iv(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __neg__(self):
        return Iv(-self.hi,-self.lo)
    def __sub__(self,b): return self+(-Iv(b))
    def __rsub__(self,b): return Iv(b)+(-self)
    def __mul__(self,b):
        b=Iv(b)
        v=[z*w for z in (self.lo,self.hi) for w in (b.lo,b.hi)]
        return Iv(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=Iv(b)
        assert b.lo*b.hi>0
        return self*Iv(1/b.hi,1/b.lo)
    def __rtruediv__(self,b): return Iv(b)/self
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        if n==0: return Iv(1)
        if n==1: return self
        y=self**(n//2)
        return y*y*(self if n%2 else 1)
    def __lt__(self,b): return self.hi<Iv(b).lo
    def __gt__(self,b): return self.lo>Iv(b).hi

    def __repr__(self):
        def fmt(n):
            return ("-" if n<0 else "")+str(abs(n)//10**10)+"."+str(abs(n)%10**10).zfill(10)
        return "["+fmt(math.floor(self.lo*10**10))+","+fmt(math.ceil(self.hi*10**10))+"]"

def root(x):
    x=Iv(x)
    assert x.lo>=0
    return Iv(F(isqrt(int(x.lo*SCALE*SCALE)),SCALE),
              F(1+isqrt(int(x.hi*SCALE*SCALE)),SCALE))

def log_core(x):
    y=(x-1)/(x+1)
    assert y.lo>=-F(1,2) and y.hi<=F(1,2)
    # With 100 terms the omitted absolute tail is <= 2*(1/2)^201/(1-1/4).
    w=y*y
    z=Iv(0)
    for j in reversed(range(100)):
        z=F(1,2*j+1)+w*z
    return 2*y*z+Iv(-F(1,10**59),F(1,10**59))

LOG2=log_core(Iv(2))
def ln(x):
    x=Iv(x)
    assert x>0
    k=0
    while x.lo>2:
        x=x/2
        k+=1
    while x.hi<1:
        x=x*2
        k-=1
    return log_core(x)+k*LOG2

def exponential(x):
    x=Iv(x)
    if max(abs(x.lo),abs(x.hi))>1:
        return exponential(x/2)**2
    z=Iv(1)
    for j in range(60,0,-1):
        z=1+x*z/j
    return z+Iv(F(-3,factorial(61)),F(3,factorial(61)))

def atan_inv(k):
    z=sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(48))
    return Iv(z,z+F(1,97*k**97))

PI=16*atan_inv(5)-4*atan_inv(239)
EULER=exponential(1)
assert PI>"3.14159265358979" and PI<"3.14159265358980"
assert EULER>"2.71828182845904" and EULER<"2.71828182845905"

def converse():
    a=Iv(1)/2
    c=4*Iv("1.6")*ln(1+root(5))
    assert c<"7.52"
    for l,r in (("1.6",3),(3,5)):
        d=Iv(l)
        U=3+root(1+16/(d*d))
        for z in (Iv(l),Iv(r)):
            w=root(4/(z+1)**2-1/(z*z))
            c=8*ln(U/w)/3
            assert c<"7.64"
    for d in (Iv(2),Iv(3),Iv(4)):
        s,a=(Iv("2.1"),Iv(".61")) if d<"2.5" else (4*d/3,d/4)
        delta=(2/(s+1)-1/d)/(1-1/d)
        c=2*d*ln((s-a+root(1+a*a))/a/delta)/(s-a)
        if d<"2.5":
            assert c<"7.28" and c/2<"3.638"
        else: assert c<"7.73"
    U=Iv(13)/3+root(1+Iv(16)/25)
    factors=[]
    for u in (Iv(".25"),Iv(".4")):
        w=1-exponential(-3*u/2)
        c=24*ln(U*(1-u)/(w-u))/13
        factors.append((w-u,w+u))
        assert c<"7.77"
    for a,_ in factors:
        for _,b in factors:
            assert 24*ln(U/root(a*b))/13<"7.77"
    x=Iv(1)/128
    rest=x*ln(4)+2*x*ln(1+x)
    assert Iv("7.77")*(1+x)+rest<"7.841656" and Iv("7.77")+rest<"7.780953"
    assert Iv("7.842")/Iv(".083714")<94 and Iv("7.781")/Iv(".1302")<60
    assert Iv("2.473")/(PI/(2*root(3)))<"2.727"
    print("converse general, pure",Iv("7.77")*(1+x)+rest,Iv("7.77")+rest)
    assert 3*EULER/32<Iv(".5")
    assert 33**33*5**32 < 32**32*6**32
    assert (33*ln(33)-32*ln(32))/32-ln(2)<ln(".6")
    energy=(root(".9")-root(".6"))**2/64
    assert energy>0

def lattice():
    V=Iv("1.8")
    A=1/root(2*EULER)
    B=1/root(2600)
    def c(m): return (A*(ln(V)+ln(2*m)/2+Iv(".5"))-B)/2
    for m,n,floor in ((1,10,".43284"),(10,100,".41275"),
                      (100,1000,".40944"),(1000,2000,".40935")):
        v=A-B+c(m)/n-B/root(n)
        assert 2*c(m)/B>root(n) and v>floor
    bound=A-B-B*B/(4*c(2000))
    assert bound>".409183"
    d=Iv(".40918")
    z=d*d/2
    assert z.lo==z.hi==F("0.0837141362")
    x=Iv(1)/128
    radial=z-x*(1+ln(z/x))
    cost=V/2*(1+1/(z/x-1))
    assert radial>".05737" and cost<".992637" and z>".083714"
    assert 1/(4*EULER)>z
    for r,m in ((".43",1),(".412",10),(".40918",100)):
        w=Iv(r)**2
        pure=w-x*(1+ln(2*w/x)+LOG2/m)
        assert pure>".1302024"
    assert (1+root(2))**2/10400<1
    for m in (1,2,3,4,5,10,50,100,1000,10000):
        k=(1+root(m+1))/2
        j=2*k*m*(m+2*k)/(2*k-1)
        j0=m*(1+root(1+m))**2

        diff=(j-j0)/j0
        assert diff.lo>-F("1e-45") and diff.hi<F("1e-45")
        lower=2*(Iv(".40918")*root(m)+(1+root(m+1))/root(2600))**2
        assert lower.hi**m<F(9,5)*factorial(m)
    print("radius>=0.40918 radial>0.05737 cost<0.992637 pure>0.1302024")
def benchmark():
    J,U=hexagon_polynomials([1000,216,-123,351])
    assert J==F(3361209896015085,625814780718299)
    assert U==F(81314193072122681,345449758956501048)
    assert J<F("5.371") and U<F(".236")
    for name,L,r,j,u,cap,table in (
        ("square",root(PI),Iv(".133474"),PI**2/2,2*(Iv(1)/3-2/PI**2),
         "137.99951",(".75275293",".28331848",".56663697")),
        ("hexagon",root(2*PI/root(3)),Iv(".139248"),Iv("5.371"),Iv(".236"),
         "137.99976",(".81306481",".33053719",".66107438"))):
        trial=(j/(r*r)+u*r*r/4-1)/2
        minr=root(2*j/(277+root(277**2-j*u)))
        assert trial<cap and trial<138 and minr<r
        R=L/2-r
        for z,s in zip((R,R*R/2,R*R),table):
            assert z>Iv(s)-Iv("5e-9") and z<Iv(s)+Iv("5e-9")
        h=99*R*R
        radial=exponential(-h/2)
        pure=Iv("1.5")*(h-1+root(h*h+1))*exponential(1-h)
        if name=="hexagon":
            assert radial<"6.145e-15" and pure<"2.001e-26" and R*R>".66107"
        r2=Iv(".03213544" if name=="hexagon" else ".03080289")
        E2=(j/(r2*r2)+u*r2*r2/4-1)/2
        R2=L/2-r2
        assert E2<2600 and R2**2>(".846726" if name=="hexagon" else ".731750")
    assert PI/(2*root(3))>".906899" and PI/(2*root(3))<".906900"
    print("A2 exact J,U and budgets 138,2600 | coefficients>0.66107,0.846726 | fixed-energy ratio<2.727")
    assert X==F("2.473")
    assert 2*F(1,1500)**2/(4*F(1))==F(1,2*1500**2)

def channels():
    # Exact channel factorization, right strip endpoint and vacuum factors.
    count=0
    for i in range(1,19):
        tau=F(i,10)
        for n in (0,1,5,80):
            y=abs(1-tau)/2+F(n,101)
            G=(1+tau)/2+y
            A,B=G-1,G-tau
            if A==B==0: continue
            b=max(B/tau,A/G)
            v=(y+abs(1-tau)/2)/tau
            assert (G-tau+G-1)/2==y and v/(1+v)<=b<=v
            inv=1/tau
            assert inv*tau==1 and y*inv+abs(1-inv)/2==v
            if n==0 and tau<1:
                assert v==(1-tau)/tau and y*inv==(inv-1)/2
            for beta,gamma in ((B/G,tau/G),(A,G)):
                if not beta: continue
                assert 1/gamma<=1+v
                for a in (F(1,2),F(61,100),F(2)):
                    # Removing the positive c_a only weakens the denominator.
                    assert (1+(beta*a)**2) <= (1+v)**2*(gamma+beta*a)**2
            count+=1
    print("channel tests",count)

def weighted_lattice():
    # Graph planes for d=(1,2) and q=5, 7. Verify the unweighted annihilator.
    from itertools import product
    for q in (5,7):
        d=(1,2)
        for a,b,c in ((1,1,2),(3,4,0),(0,0,0)):
            # Bottom block diag(d)^(-1) times a symmetric matrix.
            basis=[(1,0,a,b*pow(2,-1,q)%q),(0,1,b,c*pow(2,-1,q)%q)]
            weighted=[tuple(t*d[i%2]%q for i,t in enumerate(z)) for z in basis]
            expected={tuple((i*s+j*t)%q for s,t in zip(*weighted))
                      for i,j in product(range(q),repeat=2)}
            def sym(x,y):
                return sum(x[i+2]*y[i]-x[i]*y[i+2] for i in range(2))
            actual={x for x in product(range(q),repeat=4)
                    if all(sym(x,y)%q==0 for y in basis)}
            assert expected==actual and len(expected)==q*q
    print("weighted symplectic annihilators OK")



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
    if q in expected:
        assert hist==expected[q]
    assert sum(hist.values())==(1+q)*(1+q*q)
    assert len(incidence)==q**4-1 and set(incidence.values())=={q+1}
    if q==11:
        assert 2<F(2*q*7,3*22)<F(2*q,9)<3
        assert sum(hist[k] for k in hist if k>=3)==1300
    print("planes",q,sum(hist.values()),"incidence",q+1)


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
    print("compressed Paulis: monomial",hits,"zero",6**4-hits)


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
    print("inverse compositions",cases)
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
    assert count==364
    print("physical inverse diagonal tests",count)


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
    print("seed coefficients",cases)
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
    print("rank and Markov checks",count,"geometric and Chernoff constants OK")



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
    assert count == 768 and worst==F(1,2)
    print("energy grid", count, "max L/K",worst)

def normal_order():
    # Differential words with [D,x]=1. Compare exact multiplicities and pair counts.
    count = 0
    for d in range(12):
        for word in product('xD', repeat=d):
            terms = Counter({(0, 0): 1})
            for letter in word:
                new = Counter()
                for (a, b), v in terms.items():
                    if letter == 'D':
                        new[a, b+1] += v
                    else:
                        new[a+1, b] += v
                        if b:
                            new[a, b-1] += b*v
                terms = new
            sizes = Counter()
            for (a, b), v in terms.items():
                sizes[(d-a-b)//2] += v
            for j, v in sizes.items():
                assert v*2**j*fact(j)*fact(d-2*j) <= fact(d)
            count += 1
    print("normal-order words", count)


def falling(n, r):
    return comb(n, r)*fact(r) if n >= r else 0


def moment_codes():
    # Unnormalized binomial codes in Appendix F (Proposition F.2). Equal compressed Taylor coefficients
    # of B_i^* exp(-y N) B_j for all required orders, including degenerate products.
    cases = 0
    for K, t in product(range(2, 6), range(1, 5)):
        D = 2*t+1
        p = [1]
        for _ in range(D):
            p = [sum(p[j-b] for b in range(K) if 0 <= j-b < len(p))
                 for j in range(len(p)+K-1)]
        for k in range(D):
            assert len({sum(p[j]*j**k for j in range(i, len(p), K))
                        for i in range(K)}) == 1
        table = [(r, s) for r in range(t+1) for s in range(t+1-r)]
        for (r, s), (u, w) in product(table, repeat=2):
            # (a^*)^r a^s |n> is proportional to |n+r-s>.
            if r-s != u-w:
                assert 0 < abs((r-s)-(u-w)) < D
                continue
            for k in range(t-max(r+s, u+w)+1):
                sums = [0]*K
                for j, prob in enumerate(p):
                    n = D*j
                    if n >= max(s, w):
                        f = n+r-s
                        coeff = falling(n, s)*falling(f, u)
                        assert coeff == falling(n, w)*falling(f, r)
                        sums[j % K] += prob*coeff*f**k
                assert len(set(sums)) == 1
                cases += 1
    print("compressed filter coefficients", cases)


def noise_routes():
    cases = 0
    for eta, G in product((F(1), F(2, 5), F(7, 8), F(99, 100)),
                          (F(1), F(101, 100), F(5, 3), F(7))):
        tau = G*eta
        y = (G*(1-eta)+G-1)/2
        v = (y+abs(1-tau)/2)/tau
        if not v:
            continue
        assert v == max(1-eta, 1-1/G)/eta
        k = max(1-eta, eta*(1-1/G))
        assert k >= v/(4*(1+v))
        assert y/tau+abs(1-1/tau)/2 == v
        # Fock transition probabilities of the two successive channels vs Kraus formula in Prop. F.2.
        for n in range(8):
            for lost in range(n+1):
                for added in range(6):
                    d = n-lost
                    direct = (comb(n, lost)*eta**d*(1-eta)**lost
                              * comb(d+added, added)*(G-1)**added/G**(d+added+1))
                    kraus = ((1-1/G)**added*(1-eta)**lost/G*(eta/G)**d
                             * F(falling(n, lost)*falling(d+added, added),
                                 fact(lost)*fact(added)))
                    assert kraus == direct
                    cases += 1
    print("loss-amplifier Kraus probabilities", cases)



def estimator():
    # Exact Fock matrix elements of heterodyne vs compressed adjoint, including off-diagonals.
    # Divide both sides by sqrt(n! m! u! w!). Complex Gaussian radial
    # integration of the degree (D,D) term gives D! / (1+s)^(D+1).
    cases = nz_offdiag = 0
    for root, s in product((F(1), F(3, 5), F(1, 7)), (F(1, 4), F(1, 19))):
        kappa = root**2
        z = 1-kappa*s/(1+s)
        for n, m, u, w in product(range(7), range(7), range(5), range(5)):
            rhs = (z**(n-w)/(fact(n-w)*fact(u)*fact(w))
                   if n-w == m-u and n >= w else F(0))
            total = F(0)
            for d in range(min(m, n)+1):
                loss = ((1-kappa)**d*root**(n+m-2*d)
                        / (fact(d)*fact(n-d)*fact(m-d)))
                for l in range(min(u, w)+1):
                    D = n-d+u-l
                    if D != m-d+w-l:
                        continue
                    term = ((-(1+s)/kappa)**l*((1+s)/root)**(u+w-2*l)
                            / (fact(l)*fact(u-l)*fact(w-l)))
                    total += loss*term*fact(D)/(1+s)**D
            assert total == rhs, (root, s, n, m, u, w, total, rhs)
            nz_offdiag += int(rhs != 0 and n != m)
            cases += 1
    assert nz_offdiag==480
    print("heterodyne polynomial matrix elements", cases, "off-diagonal nonzero", nz_offdiag)


def nonzero_at_root30(a):
    # Exact reduction mod Phi_30 = x^8+x^7-x^5-x^4-x^3+x+1.
    a = list(a)
    for j in range(len(a)-1, 7, -1):
        for d, sign in ((1, -1), (3, 1), (4, 1), (5, 1), (7, -1), (8, -1)):
            a[j-d] += sign*a[j]
    return any(a[:8])


def lattice_with_auxiliary():
    # q=5, d=3, l=2. CRT label j <-> (j mod 5, j mod 3, j mod 2).
    # q-part graph state has amplitude exp(2 pi i c j^2/(2q)), with 1/2 mod q.
    roots4=((1,0),(0,1),(-1,0),(0,-1))
    consecutive=tuple(map(sum,zip(*(roots4[z] for z in range(2)))))
    assert consecutive==(1,1)  # nonzero Z_4 sum for consecutive labels
    for d in (2, 3, 5, 6, 10, 15, 30):
        assert not nonzero_at_root30([int(j % (30//d) == 0) for j in range(30)])
    cases = hits = 0
    for c, k, b in product(range(5), range(30), range(30)):
        coeff = [[0]*30 for _ in range(9)]
        for j in range(30):
            other = (j+k) % 30
            if j % 2 != other % 2:   # auxiliary inner product
                continue
            pos = 3*(other % 3)+j % 3
            phase = j*b+6*3*c*(j*j-other*other)
            coeff[pos][phase % 30] += 1
        nz = any(nonzero_at_root30(a) for a in coeff)
        assert nz == (k % 2 == b % 2 == 0 and (b-6*c*k) % 5 == 0)
        if k == b == 0:
            assert [a[0] for a in coeff] == [10 if i % 4 == 0 else 0 for i in range(9)]
        hits += nz
        cases += 1
    print("CRT auxiliary Pauli compressions", cases, "nonzero", hits)


def sharing(weights):
    # Linear shares as F_2 masks. Bit zero holds the secret, higher bits are coins.
    n, total = len(weights), sum(weights)
    shares = [[] for _ in weights]
    nextbit = 1

    def rule(i, val):
        if val*2 > total:
            return True
        if (val+sum(weights[i:]))*2 <= total:
            return False
        lo, hi = rule(i+1, val), rule(i+1, val+weights[i])
        node = i if hi is True else ('and', i, hi)
        return node if lo is False else ('or', lo, node)

    def assign(node, mask):
        nonlocal nextbit
        if type(node) is int:
            shares[node].append(mask)
            return
        op, a, b = node
        if op == 'or':
            assign(a, mask)
            assign(b, mask)
        else:
            rnd = 1 << nextbit
            nextbit += 1
            assign(a, rnd)
            assign(b, rnd ^ mask)

    assign(rule(0, 0), 1)
    assert all(len(v) <= 2**i for i, v in enumerate(shares))

    def reconstruct(S):
        basis = {}
        for i in range(n):
            if S >> i & 1:
                for row in shares[i]:
                    while row:
                        j = row.bit_length()-1
                        if j not in basis:
                            basis[j] = row
                            break
                        row ^= basis[j]
        return 0 in basis

    def mass(S):
        return sum(w for i, w in enumerate(weights) if S >> i & 1)

    full = 2**n-1
    for S in range(1 << n):
        assert reconstruct(S) == (2*mass(S) > total)
    small = [S for S in range(1 << n) if 4*mass(S) < total]
    for s, t in product(small, repeat=2):
        assert not reconstruct(s | t) and reconstruct(full ^ (s | t))

    # Explicitly trace out complements for a small instance.
    if nextbit <= 10:
        rows = sum(shares, [])
        states = [[], []]
        for key in range(1 << nextbit):
            word = sum((bin(row & key).count("1") % 2) << j for j, row in enumerate(rows))
            states[key % 2].append(word)
        states = [set(v) for v in states]
        assert len(states[0]) == len(states[1]) and states[0].isdisjoint(states[1])
        for S in range(1 << n):
            if 2*mass(S) >= total:
                continue
            mask = sum(((1 << len(shares[i]))-1) << sum(map(len, shares[:i]))
                       for i in range(n) if S >> i & 1)

            def reduced(i, j):
                return Counter((x & mask, y & mask) for x in states[i] for y in states[j]
                               if (x ^ y) & ~mask == 0)
            assert reduced(0, 0) == reduced(1, 1) and not reduced(0, 1)
    return 1 << n, len(small)**2




def gevrey_integrals():
    # I_k = integral_{-1}^1 d^{-k} exp(-a/d) dx, d=1-x*x.
    # On a panel x=c+h z expand relative to the value at the center.
    # d^2 f_z = 2 h x (k d-a) f.  Cauchy on |z|=2, Re(d)>0.
    a=F(6,5)
    N=122
    I={}
    for k in (0,1):
        total=Iv(0)
        for i in range(8):
            h=F(1,8*2**i)
            for c in (1-7*h,1-5*h):
                assert c+2*h<1 and 1-(c+2*h)**2>F(1,512)
                d=[1-c*c,-2*c*h,-h*h]
                l=mul(d,d)
                r=mul([2*h*c,2*h*h],add([-a],mul([k],d)))
                f=[F(1)]
                for n in range(N):
                    v=sum((r[j]-(n-j)*l[j+1])*f[n-j] for j in range(min(n,3)+1))
                    f.append(v/((n+1)*l[0]))
                integ=sum(f[j]/(j+1) for j in range(0,N+1,2))
                error=F(512**k,2**N)
                total+=4*h*(exponential(-a/d[0])*integ/d[0]**k+Iv(-error,error))
        # d <= 1/128 on the two end caps. The integrand increases with d.
        tail=exponential(-128*a)*128**k/128
        I[k]=total+Iv(0,tail.hi)
    # integral of the derivative of x d^{-k} exp(-a/d)
    for k in range(12):
        I[k+2]=((1-2*k)*I[k]+2*(k+a)*I[k+1])/(2*a)
    for k in range(-1,-6,-1):
        I[k]=(2*a*I[k+2]-2*(k+a)*I[k+1])/(1-2*k)
    assert all(z>0 for z in I.values())
    return I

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
        out[i+1,j,k+2]-=F(6,5)*x
    return out




def near(value,target,tol):
    assert value>F(target)-F(tol) and value<F(target)+F(tol), (value,target,tol)

def gevrey_moments():
    I=gevrey_integrals()
    v={(0,0,0):1,(2,0,0):F(-3,5)}
    deriv=[v]
    for _ in range(3):
        deriv.append(packet_deriv(deriv[-1]))
    for r,ref in ((root(PI)/12,("130.0613963295665789284","86691.2688450221","1014904583.52315")),
                  (1/(12*root(3)),("1230.000327319681","7710763.26276910","849743057638.535"))):
        mu=[Iv(1)]
        def integ(f):
            return sum(c*mu[j//2]*sum((-1)**b*comb(i//2,b)*I[k-b] for b in range(i//2+1))
                       for (i,j,k),c in f.items() if not i%2 and not j%2)
        norm=integ(times(v,v))
        for j in range(1,4):
            mu.append(integ(times(deriv[j],deriv[j]))/norm/r**(2*j))
        V={(0,0,0):-1,(2,0,0):r*r,(1,1,0):2*r,(0,2,0):1}
        g=combine((F(1,2),times(V,v)),(-1/(2*r*r),deriv[2]))
        dg=packet_deriv(g)
        n1=integ(times(v,g))/norm
        n2=integ(times(g,g))/norm
        n3=(integ(times(dg,dg))/r**2+integ(times(V,times(g,g))))/(2*norm)
        near(norm,".290863178054781114","1e-18")
        near(mu[1]*r*r,"2.8483800751629042","1e-16")
        assert n1**2<n2 and n2**2<n1*n3
        if n1<200:
            smooth=n1
            near(n1,ref[0],"1e-19")
        for z,y,e in zip((n1,n2,n3),ref,("1e-12","1e-8",".001")):
            near(z,y,e)
    r2=PI/144
    cosine=PI**2/(4*r2)+r2*(Iv(1)/3-2/PI**2)/2-F(1,2)
    near(cosine,"112.5987611465201573361","1e-19")
    print("Gevrey s=2 certified normalization, gradient, moments 1-3 and cosine mean")
    return cosine,smooth

def pair_bounds():
    for d in range(91):
        for s in (1,2,3):
            b=sum(fact(d)//(2**j*fact(j)*fact(d-2*j))*fact(d-2*j)**s
                  for j in range(d//2+1))
            assert F(b,fact(d)**s)<sum(F(1,2**j*fact(j)) for j in range(d//2+2))
    # beta' clamp and Paley-Zygmund threshold on representative rational grids.
    for s in (F(6,5),F(2),F(4)):
        for beta in (F(1,2),F(3,5),1,2):
            assert F(1,2)/min(1,beta)<s
    # Taylor kernel norm and a second moment check for Paley-Zygmund.
    for k in range(1,51):
        poly=power([1,-1],k-1)
        assert int0(mul(poly,poly),1)==F(1,2*k-1)
        values=[(n+k)**k for n in (0,k,k**4,3*k**4)]
        mean=F(sum(values),4)
        prob=F(sum(2*v>=mean for v in values),4)
        assert prob*sum(v*v for v in values)>=mean**2
    print("Gevrey factorial pairing d<=90, s=1,2,3 and Taylor/PZ checks")

def gkp_comparison(means):
    # Isolate tiny quantities before squaring. Work on a finer absolute grid
    # for exponentials and use rational end points for all comparisons.
    global SCALE
    small=SCALE
    SCALE=10**530
    def pm(x):
        return Iv(-x.hi,x.hi)
    def theta(t):
        q=exponential(-2*t)
        u=exponential(-PI*(1+q)/(4*(1-q)))
        slope=PI*q/(1-q)**2
        assert u<"1e-70"
        b=2*root(2)*u
        # Square shells: omitted value <=5u^4, log-u derivative <=100u^4.
        nu=[-slope*(sign*b+pm(100*u**4))/(2*(1+sign*b+pm(5*u**4)))
            for sign in (1,-1)]
        return q/(1-q)+sum(nu)/2,nu[1]-nu[0],b,q,u
    def upper(n,p):
        # Integral for U_S. Cauchy-Schwarz between adjacent even moments
        # bounds the odd moments. Factor the common Gaussian out first.
        lam=1-p
        t2=25*PI/(36*p)
        b=root(p*(2*n+1))
        poly=[2*b*b+lam+1,(2+root(2))*b,Iv(3)/4+1/root(2)]
        even=[Iv(1)/lam]
        for j in (1,2):
            even.append((t2**j+2*j*even[-1])/lam)
        mom=[even[0],root(even[0]*even[1]),even[1],root(even[1]*even[2]),even[2]]
        integral=sum(v*w for v,w in zip(mul(poly,poly),mom))
        return PI*root(integral)*exponential(-lam*t2/4)/(2*root(6))
    def lower(j,p,q,b0):
        s=1-(1-p)*q
        r=p*q/s
        u=exponential(-PI*(1-p)*q/(4*s))
        assert u<".001" and b0<2*root(2)*u
        # Bound shell sums after the four axial sites at max-norm 2.
        # For l>=3 the ratios of l^3 u^(l*l) are below 1/2.
        assert 4+12*u+2*8*3*u**5<5
        assert 16+12*8*u+2*16*3**3*u**5<100
        x=PI/(2*s)
        prev,cur=Iv(0),exponential(-x/2)
        for k in range(j):
            prev,cur=cur,((2*k+1-x)*cur-k*prev)/(k+1)
        b=2*root(2)*u*cur
        diff=2*(b-b0)/(1-b0*b0)
        assert diff>0 or diff<0
        gap=(diff if diff>0 else -diff)-24*u**4
        vmax=max(((1+b)/(1+b0)).hi,((1-b)/(1-b0)).hi)+12*u**4
        assert gap>0
        return (1-r)*r**j*gap**2/(16*vmax)
    data=(("cosine",".00442094371666213517","7.960940813e-73","3.5178328e-148",29,31,"1.06e-107","1.39e-90"),
          ("smooth",".00382963462711228985","1.296812329e-84","8.0813863e-172",34,35,"3.08e-120","1.14e-99"))
    certified=[]
    for n,(name,mid,split,lead,j1,j2,l1,l2) in zip(means,data):
        lo,hi=F(mid)-F("5e-21"),F(mid)+F("5e-21")
        assert theta(lo)[0]>n and theta(hi)[0]<n
        _,delta,b0,q,u0=theta(Iv(lo,hi))
        near(delta/F(split),1,"1e-8")
        coeff=delta**2/(4*(root(n+delta/2)+root(n-delta/2))**2)
        near(coeff/F(lead),1,"1e-7")
        # Derive ||G^{-1/2} - I|| bound programmatically from upstream u0 < 1e-70 and b0.
        g_norm=b0+5*u0**4
        assert g_norm<F(1,2)
        c_bound=g_norm/(root(1-g_norm)*(1+root(1-g_norm)))
        assert c_bound<"1e-69"
        c=Iv(0,c_bound.hi)
        u=exponential(-PI*q/(5*(1-F(4,5)*q)))
        a=2*u/(1-u**3)
        perturb=2*c+c*c+(1+c)**2*a*(2+a)
        assert perturb<".207342"
        if n<120:
            near(perturb,".207341","5e-7")
        else:
            near(perturb,".203625","5e-7")
        for j,p,L,U in ((j1,F(".001"),l1,"5e-234"),(j2,F(".002"),l2,"7e-116")):
            assert lower(j,p,q,b0)>L and upper(n,p)<U and F(L)>F(U)
            certified.append((name,p,j,L,U))
            print("p",p,"j",j,"Gaussian best >",L,"comb Petz <",U)
    SCALE=small
    print("two matched means, damping brackets, leading coefficients and Delta_H<0.207342")
    return certified

def allocation():
    trials=big=0
    for m in range(1,5):
        for logs in product((0,3,7), repeat=m):
            a=sorted((2**x for x in logs),reverse=True)
            for bits in (1,3,6):
                for h in range(1,m+1):
                    power=F(prod(a[:h]),2**bits)
                    if h==m or a[h]**h<=power:
                        break
                assert a[h-1]**h>power
                discrete=min(sum(F(x,2**e) for x,e in zip(a,alloc))
                             for alloc in product(range(bits+1),repeat=m) if sum(alloc)==bits)
                left=(discrete-sum(a[h:]))/h
                assert left>0 and left**h>=power
                trials+=1
    # Run-length encoded weak blocks, including unequal precisions.
    for h,t,per,length in product((1,5,71),(256,1024),(128,200,256),(1<<20,10**8,10**14)):
        for runs in ([(per,length)], [(t,length//4),(per,length),(80,length//3),(40,length//8)]):
            m=h+sum(n for w,n in runs)
            T=h*t+sum(w*n for w,n in runs)
            if T<128*m or T<=4096*h*t:
                continue
            j=((T-1)//(h*t)).bit_length()
            r=h*j
            assert (1<<(j-1))*h*t<T<=(1<<j)*h*t and 10*(h+r)*t<=T
            W=g=0
            rem=0
            n=r
            for w,length0 in runs:
                if w<64:
                    break
                rem+=length0
                while rem>=n:
                    W+=n*w
                    rem-=n
                    n*=2
                    g+=1
            assert 5*W>=T and 2**g<=1+W//64
            assert F(W,5120)-g*LOG2>F(W,16384)
            assert F(T,81920)-LOG2>F(T,2**20)
            big+=1
    print("allocation grids",trials,"large weak-mode groupings",big)

def hetero_energy():
    assert F(3,512*4096)>=F(1,2**20)
    assert F(3,256)-F(7,640)==F(1,1280)
    assert 2*EULER**2/64<F(1,2) and 4*root(F(2,2**14))<F(1,8)
    assert F(3,4)+root(2)/6<1
    assert LOG2<".7" and ln(1+F(10**5,64))<F(10**5,8192)
    assert F(1,5120)-F(1,8192)>F(1,16384)
    assert F(101,100)**100*300<2**50
    assert 2*F(1,1000)/(1-F(1,1000))<F(1,128)
    assert (1+ln(12))/4<1 and ln(F(3,2))/3>F(13,100)
    for n in range(1,81):
        assert n**n<3**n*fact(n)
        for d,l in ((5,2),(7,4),(6,5)):
            a=2**n
            L2=F(2*n*l*2,3*d)
            assert L2**n*F(d,2*l)**n/a==F(n,3)**n
            assert F(3,8)**2*L2/4==F(3*n*l*2,128*d)
    count=0
    for m,j in product(range(1,61),range(2,41)):
        assert 3*comb(m+(j-1)//2,m)<=2*comb(m+j-1,m)
        count+=1
    for J,r in product(range(9),(F(1,8),F(7,9),F(99,100))):
        for n in range(30):
            val=sum(comb(n,d)*r**(n-d) for d in range(min(n,J)+1))
            assert val<=(J+1)/(1-r)**(J+1)
    for s in (F(1,4),F(1,19),F(1,999)):
        assert (1+s)**2/(1+2*s-s*s/2)<=1+3*s*s/2
        for kap in (1,F(1,33),F(1,100000)):
            rho=kap*s/2
            assert 1-2*rho/3<=1 and 2-2*rho/3>=F(3,2)
            for t in (rho/2,rho):
                y=t/(kap-t)
                assert s/4<=y<=s and t**4<=kap*y*y
    print("energy dimension ratios",count,"rank, deconvolution, compressed map and barrier")

def sharing_checks():
    families=[[1],[1]*3,[1,2,3,4],[2,2,3,3,4],[10,7,5,9,2,1],[1]*8,
              [3,7,2,11,4,9,6,1,5]]
    families.extend(product((1,2,4),repeat=4))
    sizes,pairs=zip(*(sharing(w) for w in families))
    print("weighted sharing sets",sum(sizes),"unknown-location support pairs",sum(pairs))

def composite_crt():
    count=0
    for q,d,l in ((5,3,4),(7,5,6),(3,4,5),(7,3,8)):
        Q=q*d*l
        for j in range(Q):
            for b in range(Q):
                pieces=sum((Q//t)*pow(Q//t,-1,t)*(j%t)*b for t in (q,d,l))
                assert (j*b-pieces)%Q==0
        # Direct sum over the auxiliary coordinate. A nontrivial character
        # cancels by uniform multiplicities around its finite orbit.
        for a,k,b in product(range(d),range(d*l),range(d*l)):
            seen=Counter()
            for j in range(a,d*l,d):
                if (j+k)%l==j%l:
                    seen[(pow(q,-1,d*l)*j*b)%(d*l)]+=1
            size=l//math.gcd(l,b)
            assert len(seen)==(0 if k%l else size)
            if seen:
                assert set(seen.values())=={l//size}
                assert all((i+d*l//size)%(d*l) in seen for i in seen)
            assert (len(seen)==1)==(k%l==0 and b%l==0)
            count+=1
    print("additional CRT character sums",count)

def analytic_checks():
    # Rational unit circle and hyperbola give exact sine/cosine data
    # on 20 complex angles. Check conjugate and bilinear products.
    angles=0
    for x,y in product((0,1,2,3,5),(1,2,3,7)):
        sn,cs=F(2*x,1+x*x),F(1-x*x,1+x*x)
        ch,sh=F(y*y+1,2*y),F(y*y-1,2*y)
        a,b,c,d=sn*ch,cs*sh,cs*ch,-sn*sh
        assert a*a-b*b+c*c-d*d==1 and a*b+c*d==0
        for n in (0,1,2,3,7,11,32,64,125):
            assert sum(comb(n,k)*(a*a+b*b)**(n-k)*(c*c+d*d)**k for k in range(n+1))==(ch*ch+sh*sh)**n
            angles+=1
    def th(x):
        u=exponential(-2*x)
        return (1-u)/(1+u)
    for t,M,n in ((2,2,59),(3,8,35),(5,10,19),(20,3,6)):
        a0=ln(t+root(t*t-1))/2
        c=PI/(4*a0)
        u=th(c*PI/2)
        assert 8*M*u**n<1 and 8*M*u**(n-1)>1
        for p in map(F,(".001",".01",".2",".999")):
            z=th(c*root(p))
            assert z>root(p)*th(c) and u>z
        # Exact rational nodes, maximum Lagrange majorant and remainder.
        z=[F(i,2*n) for i in range(n+1)]
        w=F(4,5)
        leb=inter=0
        for j,t0 in enumerate(z):
            den=prod(t0-v for v in z if v!=t0)
            leb+=prod(1+v for v in z if v!=t0)/abs(den)
            inter+=prod(w-v for v in z if v!=t0)/den/(2-t0)
        assert 1/(2-w)-inter==prod((w-v)/(2-v) for v in z)/(2-w)
        assert leb<F((8*n)**n,fact(n))<(8*EULER)**n
        assert prod((w-v)/(1-w*v) for v in z)<w**(n+1)
    assert F(1,8)**2/16==F(1,1024)
    assert (F(1,4)/4)**2==F(1,256)
    print("complex angles",angles,"Blaschke degrees 59 35 19 6")

def weyl():
    # For |i><j| divide the displacement polynomial by sqrt(i!j!).
    # Angular orthogonality requires i-j=k-l. Twice the radial variable
    # supplies |xi|^2. Compare the exact commutator Dirichlet matrix.
    count=hits=0
    for i,j,k,l in product(range(10),repeat=4):
        a=b=0
        if i-j==k-l:
            for r,s in product(range(min(i,j)+1),range(min(k,l)+1)):
                v=i+l-r-s
                den=prod(fact(x) for x in (i-r,j-r,k-s,l-s,r,s))
                u=F((-1)**(i+k-r-s)*fact(v),den)
                a+=u
                b+=2*(v+1)*u
        assert a==(F(1,fact(i)*fact(j)) if (i,j)==(k,l) else 0)
        cross=0
        if k-i==l-j and abs(i-k)==1:
            cross=F(-2,fact(min(i,k))*fact(min(j,l)))
            hits+=1
        assert b==2*(i+j+1)*a+cross
        count+=1
    assert hits==162
    # Odd adjacencies of the amplified idler: sum (n+1)r^n via
    # factorial moments. The odd term must reverse sign on reflection.
    for beta in (F(1,13),F(4,7),F(3)):
        G=1+beta
        r=beta/G
        for k in range(16):
            # sum C(n+1,k+1) r^n, divided by G^2
            assert r**k/(1-r)**(k+2)/G**2==beta**k
        assert 4*r**640*(2+640/G)/2<F("1e-70")
        # In the idler D matrix the coefficient is proportional to
        # i*(alpha+conj(alpha)), with alpha=(-P+iQ)/sqrt(2 beta).
        # Sum the two geometric Fock populations and the odd adjacency
        # as Taylor series in x=|xi|^2/(2 beta), stripping exp(-x/2).
        for k in range(13):
            c=(-beta)**k/F(fact(k))
            pop=(1+(k+1))*c/2
            target=c-(beta/2*((-beta)**(k-1)/fact(k-1)) if k else 0)
            assert pop==target
            adj=(-1)**k*r**k/((1-r)**(k+2)*G**2*fact(k))
            for xp in (1,-2,0,5):
                raw=-F(xp,4)*adj
                expected=F(xp,4)*c
                assert -raw==expected and (raw!=expected)==bool(xp)
        # Reflected heterodyne on (|0>+i|1>)/sqrt(2).
        # Sum the shared-signal rows exp(-G t) * (1+n/G/t+...) at
        # t=|b|^2 via Poisson moments at mean beta*t.
        for t,y in ((F(1,4),F(1,2)),(F(5,4),F(-1)),(F(2),F(1))):
            mean=beta*t
            diagonal=1+(mean**2+mean)/(G*beta*t)
            odd=2*y*mean/(beta*t)
            assert diagonal==2-r+r*t and odd==2*y and odd!=-2*y
    # Weyl phase left after j -> j+k and b' -> b-h*l.
    for a,b,k,l,j in product(range(-2,3),repeat=5):
        assert b*(a+2*j)-(b-l)*(a+2*j+k)==2*j*l+l*a-(b-l)*k
    q=4093
    assert min(k*k+min(64*k%q,-64*k%q)**2 for k in range(1,q))==4097
    print("Weyl norm and commutators",count,"cross",hits,"idler moments, Poisson phases")

def filtered_ldl():
    # One-sided spaced codes with precisely t equal moments. The two
    # loss-shifted bases are orthogonal for distinct shifts, so their
    # unnormalized LDL pivots are scalar diagonal generating functions.
    # Use a triangular change of basis to introduce mixed columns. Exact
    # elimination on power series recovers each pivot through order t+1.
    tests=0
    for t in range(1,8):
        step=t+1
        size=t+2
        def times0(a,b):
            return mul(a,b)[:size]
        def divide(a,b):
            assert b[0]
            out=[]
            for i,c in enumerate(a):
                out.append(F(c-sum(out[j]*b[i-j] for j in range(i)),b[0]))
            return out
        pivots=[]
        for bit in (0,1):
            diag=[]
            for d in range(t+1):
                coeff=[sum(comb(step,j)*falling(step*j,d)*(step*j-d)**k
                           for j in range(bit,step+1,2)) for k in range(size)]
                diag.append([F(c,fact(k)) for k,c in enumerate(coeff)])
            mat={(i,j):[sum(comb(i,h)*comb(j,h)*diag[h][k] for h in range(j+1))
                        for k in range(size)] for i in range(t+1) for j in range(i+1)}
            row=[]
            for j in range(t+1):
                pivot=mat[j,j]
                assert pivot==diag[j]
                row.append(pivot)
                for i in range(j+1,t+1):
                    factor=divide(mat[i,j],pivot)
                    for l in range(j+1,i+1):
                        mat[i,l]=[x-y for x,y in zip(mat[i,l],times0(factor,mat[l,j]))]
            pivots.append(row)
        for d in range(t+1):
            k=step-d
            v,w=pivots[0][d],pivots[1][d]
            assert v[:k]==w[:k] and v[k]!=w[k]
            tests+=k+1
    print("filtered Gram LDL Taylor coefficients",tests)

def two_mode_heterodyne():
    # Tensor the actual integrated matrix elements of Appendix G (Proposition G.2), then compare
    # with the independently formed compressed adjoint of a matrix unit.
    count=nonzero=0
    for h,s in product((F(1),F(1,3),F(3,5)),(F(1,4),F(1,19))):
        k=h*h
        z=1-k*s/(1+s)
        table=[]
        for n,m,u,w in product(range(3),repeat=4):
            val=F(0)
            for d in range(min(n,m)+1):
                for l in range(min(u,w)+1):
                    j=n+u-l-d
                    if j!=m+w-l-d:
                        continue
                    Z=prod(fact(i) for i in (n-d,m-d,d,u-l,w-l,l))
                    val+=((1-k)**d*h**(n+m-2*d)*(-(1+s)/k)**l*((1+s)/h)**(u+w-2*l)
                          *fact(j)/((1+s)**j*Z))
            table.append((val,n-w,m-u,fact(w)*fact(u)))
        for (v,x,y,f),(r,a,b,g) in product(table,repeat=2):
            want=(z**(x+a)/(fact(x)*fact(a)*f*g) if x==y and a==b and min(x,a)>=0 else 0)
            assert v*r==want
            nonzero+=int(want!=0)
            count+=1
    print("two-mode heterodyne products",count,"nonzero",nonzero)

def trial_certificates():
    # Exact critical photon numbers, all 80 displayed values of the 16-row Table III (Sec. III / App. D),
    # and sharpened unrestricted ratios 2.473/(pi/2) < 1.575 and 2.473/(pi/sqrt(3)) < 1.364.
    J, U = hexagon_polynomials([1000, 216, -123, 351])
    assert J == F(3361209896015085, 625814780718299)
    assert U == F(81314193072122681, 345449758956501048)
    # Exact manuscript Table III (Sec. III / App. D): (E, r_10, R_10, R2h_10, R2_10, r_plus)
    table_spec = {
        "square": (
            (3,    "0.8424210470", "0.0438058784", "0.0009594774", "0.0019189549", "0.84242104703843"),
            (5,    "0.6706864935", "0.2155404319", "0.0232288388", "0.0464576777", "0.67068649354849"),
            (10,   "0.4849357297", "0.4012911956", "0.0805173118", "0.1610346237", "0.48493572977747"),
            (20,   "0.3469641581", "0.5392627672", "0.1454021660", "0.2908043321", "0.34696415817476"),
            (30,   "0.2844387609", "0.6017881645", "0.1810744974", "0.3621489949", "0.28443876091906"),
            (50,   "0.2210451816", "0.6651817437", "0.2212333761", "0.4424667522", "0.22104518166345"),
            (138,  "0.1334737624", "0.7527531629", "0.2833186621", "0.5666373243", "0.13347376248191"),
            (2600, "0.0308028889", "0.8554240364", "0.3658751410", "0.7317502821", "0.03080288897978"),
        ),
        "A2": (
            (3,    "0.8788004844", "0.0735123224", "0.0027020307", "0.0054040615", "0.87880048446320"),
            (5,    "0.6996776585", "0.2526351483", "0.0319122590", "0.0638245181", "0.69967765855852"),
            (10,   "0.5059074286", "0.4464053781", "0.0996388808", "0.1992777616", "0.50590742867723"),
            (20,   "0.3619710351", "0.5903417717", "0.1742517037", "0.3485034074", "0.36197103515341"),
            (30,   "0.2967416026", "0.6555712041", "0.2148868018", "0.4297736037", "0.29674160266932"),
            (50,   "0.2306061843", "0.7217066224", "0.2604302244", "0.5208604489", "0.23060618438557"),
            (138,  "0.1392470228", "0.8130657840", "0.3305379845", "0.6610759691", "0.13924702284906"),
            (2600, "0.0321352353", "0.9201775715", "0.4233633816", "0.8467267632", "0.03213523530292"),
        ),
    }
    rows = 0
    for name, L2, j, u, crit_lo, crit_hi, limit in (
        ("square", PI, PI**2/2, 2*(Iv(1)/3-2/PI**2), "2.6672537647", "2.6672537648", "1.575"),
        ("A2", 2*PI/root(3), Iv(J), Iv(U), "2.4878351079", "2.4878351080", "1.364"),
    ):
        a = root(L2)/2
        def energy(r):
            return (j/r**2 + u*r**2/4 - 1)/2
        assert j > u*a**4/4 and u > 0
        crit = energy(a)
        assert crit > crit_lo and crit < crit_hi
        ratio = Iv("2.473")/(L2/2)
        assert ratio < limit
        last = Iv(0)
        for E, r_s, R_s, R2h_s, R2_s, rp_s in table_spec[name]:
            C0 = 2*E+1
            r = root(2*j/(C0+root(C0*C0-j*u)))
            R = a-r
            assert r > 0 and R > last
            last = R
            assert energy(r).lo <= E <= energy(r).hi
            h = int(r.hi*10**14)+1
            assert F(h, 10**14) == F(rp_s)
            rp = Iv(F(rp_s))
            assert r < rp and rp < a and energy(rp) < E
            Rp = a-rp
            for x, y, disp in zip((r, R, R**2/2, R**2), (rp, Rp, Rp**2/2, Rp**2), (r_s, R_s, R2h_s, R2_s)):
                d_lo = F(disp)
                assert d_lo < min(x.lo, y.lo) and max(x.hi, y.hi) < d_lo + F(1, 10**10)
            rows += 1
    assert rows == 16
    assert PI/2 > "1.5707963267" and PI/root(3) > "1.8137993642"
    print("A2/square E_crit, 16 trial radii (80 table entries bound) | unconstrained ratio<1.364 (square<1.575)")

def a2_unconstrained_certificates():
    # Exact algebraic identities for W_{k,l}, A2 shell lower bound 3n^2/4 >= 3+3(n-2),
    # and uniform perturbation bounds on 0 < p <= 1/5 with t = p^2 (Prop. 2 / App. D).
    def W_mat(k, l):
        # Entries in Gaussian integers (re, im)
        out = [[(0,0),(0,0)],[(0,0),(0,0)]]
        phase = [(1,0),(0,-1),(-1,0),(0,1)] # (-i)^r
        for nu in (0, 1):
            mu = (nu + k) % 2
            out[mu][nu] = phase[(l * (2*nu + k)) % 4]
        return out
    def cmul(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
    def cadd(a, b): return (a[0]+b[0], a[1]+b[1])
    def cconj(a): return (a[0], -a[1])
    def mmul(A, B):
        return [[cadd(cmul(A[i][0],B[0][j]), cmul(A[i][1],B[1][j])) for j in (0,1)] for i in (0,1)]
    I2g = [[(1,0),(0,0)],[(0,0),(1,0)]]
    for k, l in product(range(-3, 4), repeat=2):
        W = W_mat(k, l)
        Wm = W_mat(-k, -l)
        Wdag = [[cconj(W[j][i]) for j in (0,1)] for i in (0,1)]
        Wt = [[W[j][i] for j in (0,1)] for i in (0,1)]
        sgn = -1 if (k*l) % 2 else 1
        assert W == Wm and W == Wdag and mmul(W, W) == I2g
        assert Wt == [[(sgn*W[i][j][0], sgn*W[i][j][1]) for j in (0,1)] for i in (0,1)]
    # First A2 shell: (1,0), (-1,0), (0,1), (0,-1), (1,-1), (-1,1) -> 2(X + Z - Y)
    Y_mat = [[(0,0),(0,-1)],[(0,1),(0,0)]]
    assert W_mat(1, -1) == Y_mat
    W1m1_T = [[W_mat(1, -1)[j][i] for j in (0,1)] for i in (0,1)]
    assert W1m1_T == [[(0,0),(0,1)],[(0,-1),(0,0)]] # -Y
    # Shell quadratic lower bound Q_m >= 3n^2/4 >= 3+3(n-2) for n >= 2
    for n in range(2, 40):
        assert 3*n*n >= 4*(3 + 3*(n-2))
        pts = [(k, l) for k in range(-n, n+1) for l in range(-n, n+1)
               if max(abs(k), abs(l), abs(k+l)) == n]
        assert len(pts) == 6*n
        assert all(4*(k*k + k*l + l*l) >= 3*n*n for k, l in pts)
    # Uniform bounds for 0 < p <= 1/5 with t = p^2
    eta_q2 = Iv("0.8") * exponential(-Iv(2)/25)
    assert eta_q2 > "0.736"
    s_max = 1 - Iv("0.736")
    assert s_max.lo == s_max.hi == F("0.264")
    for L2, is_a2 in ((PI, False), (2*PI/root(3), True)):
        beta_lo = (L2/4) * Iv("0.736") / Iv("0.264")
        gamma_lo = (L2/4) * (1 + exponential(-Iv(2)/25)) / (1 - exponential(-Iv(2)/25))
        assert beta_lo > "2.18" and gamma_lo > "19.63"
        def T_shell(x):
            u = exponential(-x)
            if is_a2:
                return 6*u + 6*(u**3)*(2 - u**3)/((1 - u**3)**2)
            a0 = 2*u/(1 - u**3)
            return a0*(2 + a0)
        g0 = T_shell(Iv("19.63"))
        b0 = T_shell(Iv("2.18"))
        assert g0 < Iv("2e-8") and (g0 + b0)/(1 - g0) < Iv("0.70")
    print("A2 unconstrained Weyl phases, shells n<=39, p<=1/5 bounds g<2e-8 Delta*<0.70 OK")

def agn_converse_checks():
    # Zero-tolerance exact rational checks for the Neyman-Pearson AGN converses (Props. 1 and 4 / Apps. A and E).
    # 1. Exact i.i.d. grid using m-th powers directly (no floating or 1e-40 tolerance).
    checks = 0
    for m in (1, 2, 3, 5):
        for K in (2, 3, 4, 8, 16):
            W = F(2, K)  # w_*^m = 2/K <= 1 always since K >= 2
            assert 0 < W <= 1 and max(F(1), 1/W) / K == F(1, 2)
            for v in (F(1, 1000), F(1, 50), F(1, 5), F(1, 2), F(2)):
                V = v**m
                if V >= W:
                    assert max(F(1), 1/V) / K <= F(1, 2)
                else:
                    assert W/V > 1 and (W/V)*K*V == 2
                checks += 1
    # 2. Exact rational Gamma(m,1) median bounds m - 1/3 < b_m < m for m = 1..40.
    def exp_trunc(x, n):
        return sum(x**j/fact(j) for j in range(n+1))
    for m in range(1, 41):
        xm = F(m)
        assert exp_trunc(xm, 2*m) > 2*exp_trunc(xm, m-1)
        am = xm - F(1, 3)
        n = 4*m + 10
        upper = exp_trunc(am, n) + am**(n+1)/(fact(n+1)*(1 - am/(n+2)))
        assert upper < 2*exp_trunc(am, m-1)
    # 3. Exact heterogeneous water-filling checks at K and K/2 via common integer power N = lcm(1..m).
    het_cases = (
        ((F(100), F(100)), 2),
        ((F(400), F(50)), 2),
        ((F(500), F(200), F(20)), 4),
        ((F(1000), F(300), F(100), F(10)), 8),
        ((F(500), F(500), F(500), F(500)), 3),
        ((F(4), F(2), F(1)), 2),
        ((F(8), F(4), F(1)), 4),
        ((F(1, 2), F(1, 4)), 2),
        ((F(1), F(1, 2)), 2),
        ((F(1), F(1)), 4),
        ((F(9, 2), F(4), F(2)), 2),
        ((F(9, 2), F(4), F(1)), 2),
        ((F(2),), 2),
        ((F(2),), 4),
        ((F(2), F(1, 3)), 8),
        ((F(4), F(2), F(1, 2)), 16),
        ((F(2), F(2), F(2, 3)), 32),
    )
    for a_vec, K in het_cases:
        a = sorted(a_vec, reverse=True)
        N = math.lcm(*range(1, len(a)+1))
        A = [x**N for x in a]
        def level(B):
            if B == 1:
                return A[0]
            hits = []
            for h in range(1, len(a)+1):
                Z = (prod(a[:h])/B)**(N//h)
                if A[h-1] > Z and (h == len(a) or Z >= A[h]):
                    hits.append(Z)
            assert len(hits) == 1
            return hits[0]
        H = level(F(K))
        U = level(F(K, 2))
        R = [min(x, U) for x in A]
        W_vec = [max(F(1), y)/x for x, y in zip(A, R)]
        assert prod(max(F(1), x/H) for x in A) == F(K)**N
        assert prod(max(F(1), x/U) for x in A) == F(K, 2)**N
        assert H < U <= 2**N * H
        assert prod(max(F(1), 1/w) for w in W_vec) <= F(K, 2)**N
        assert prod(max(F(1), y/H) for y in R) == 2**N
        assert all(min(y, H) == min(x, H) for x, y in zip(A, R))
        checks += 1
    # 4. Exact rational constants & double-exponential log-concavity identities for the 2*log(2)*T bound.
    assert Iv(11)/8 < 2*LOG2 and LOG2 < F(3, 4) and 2**8 > 6**3
    assert (1 + 8*LOG2/3) * exponential(-8*LOG2/3) < F(1, 2)
    assert F(2, 3)**2 < F(1, 2)
    for x, y, A_val, B_val in ((F(3, 2), F(4, 3), F(1, 5), F(1, 7)), (F(2), F(1), F(3, 10), F(1, 10))):
        H0 = (x*A_val - y*B_val)/(x - y)
        H1 = (-A_val + B_val)/(x - y)
        H2 = (A_val/x - B_val/y)/(x - y)
        assert H0*H2 - H1*H1 == -A_val*B_val/(x*y)
        assert H1 + H0/x == B_val/x
    assert checks == 117
    print("AGN Neyman-Pearson exact converse checks", checks, "(zero tolerance; Gamma medians m<=40)")

def hard_cutoff_checks():
    # Exact algebraic and interval checks for Proposition 6 (App. C; fixed-mean hard Fock cutoff N_max = Theta(v^{-2})).
    # 1. Joukowsky slit-disk propagation constant and non-asymptotic bounds.
    checks = 0
    for r_over_R in (F(1, 2), F(1, 4), F(1, 10), F(1, 100)):
        u = Iv(1)/r_over_R
        a = ln(u + root(u*u - 1))
        b = ln(2*u + root(4*u*u - 1))
        assert 0 < a < b
        theta = 1 - a/b
        lam = a/(b - a)
        assert 0 < theta < 1 and lam > 0
        # Verify (1-theta)/theta == lam via exact contains-zero interval check
        d_lam = (1 - theta)/theta - lam
        assert d_lam.lo <= 0 <= d_lam.hi
        checks += 1
    # 2. Chebyshev covariance inequality for U^dag N U <= E_f I on test photon laws and cutoffs.
    for L in (2, 5, 10, 25):
        for t_q in (F(1, 10), F(1, 2), F(9, 10)):  # q = e^{-2t}
            # Nonincreasing weight h(n) = q^n * 1_{n <= L}
            probs = [F(1, (n+1)*(n+2)) for n in range(L + 5)]
            probs[-1] += 1 - sum(probs)
            mean_n = sum(n*p for n, p in enumerate(probs))
            h_vals = [t_q**n if n <= L else F(0) for n in range(len(probs))]
            lhs = sum(n*h*p for n, (h, p) in enumerate(zip(h_vals, probs)))
            rhs = mean_n * sum(h*p for h, p in zip(h_vals, probs))
            assert lhs <= rhs
            checks += 1
    # 3. Exact optimal b_lam(A) and gamma_lam(A) identities + negative-binomial idler tail on 0 < v <= 1/2.
    for lam in (1, 2):
        for R2, A in ((F(1, 4), F(1)), (F(1), F(10)), (F(2), F(100))):
            b_opt = (root(lam*lam + 4*R2/A) - lam)/2
            gam = (root(A*A*lam*lam + 4*A*R2) - A*lam)/2
            d1 = A*b_opt - gam
            d2 = R2/(lam + b_opt) - gam
            assert d1.lo <= 0 <= d1.hi
            assert d2.lo <= 0 <= d2.hi
            assert gam > 0 and gam < R2/lam
            checks += 1
    for m, L in ((1, 1), (1, 10), (2, 5), (3, 4)):
        for v in (F(1, 100), F(1, 4), F(1, 2)):
            # E[2^{K_2}] = (1-v)^{-(n+m)} <= 2^{L+m}, so at L_2 = 2(L+m), q_E <= 2^{-(L+m+1)}
            L2 = 2*(L + m)
            mgf = (1 - v)**(-(L + m))
            assert mgf <= 2**(L + m) and mgf / (2**(L2 + 1)) <= F(1, 2**(L + m + 1))
            checks += 1
    print("hard-cutoff quadratic law algebra checks", checks)

def static_criterion_checks():
    # Exact rational checks for unified static Weyl criterion (Prop. 5 / App. F) on 0 < v <= 1/2.
    count = 0
    for num in range(1, 51):
        v = F(num, 100) # 0.01 .. 0.50
        # 2x2 block B_v^{(2)} = (1/(1+v)) [[1, -v], [-v, (1+v)^2 + v^2]]
        b11 = F(1, 1) / (1 + v)
        b12 = -v / (1 + v)
        b22 = ((1 + v)**2 + v**2) / (1 + v)
        det = b11*b22 - b12*b12
        tr = b11 + b22
        assert det == 1 and tr == 2 + 2*v*v/(1 + v) and tr <= F(7, 3)
        # Check lambda_min > 1/2 via characteristic polynomial at 1/2: (1/2)^2 - tr/2 + 1 > 0
        assert F(1, 4) - tr/2 + 1 > 0
        # Check r_env bound: 2(1+v)^2/v - 1 <= 4/v
        assert 2*(1 + v)**2/v - 1 <= F(4, 1)/v
        # Check admissible tau range 1/(1+v) <= tau <= 1/(1-v) lies in [2/3, 2]
        assert F(1, 1)/(1 + v) >= F(2, 3) and F(1, 1)/(1 - v) <= 2
        count += 1
    print("static Weyl criterion all-channel algebra checks", count)

def separation_certificates(certified_pairs):
    # Exact rational separation factors derived directly from gkp_comparison() thresholds (no duplication).
    expected = (
        (F(53, 25), 126),
        (F(139, 70), 25),
        (F(154, 25), 113),
        (F(57, 35), 16),
    )
    assert len(certified_pairs) == 4
    for (name, p, j, low, high), (m0, k) in zip(certified_pairs, expected):
        q = F(low)/F(high)
        assert 10**k < q < 10**(k+1) and q == m0*10**k
        d = k + ln(Iv(m0))/ln(Iv(10))
        assert k < d.lo <= d.hi < k+1 and d.hi - d.lo < F("1e-54")
        assert int(d.lo*10**10) == int(d.hi*10**10)
    print("exact separation orders certified: >126, >25, >113, >16 (exact rational ratios)")

def full_regime_erasure_and_aux_checks():
    # Exact rational checks for Theorem 4 / Proposition G.1 across all 0 < vD <= 1/128
    # and auxiliary checks (Appendix H ratio perturbation < 10.07 u^4 < 12 u^4; coprime CRT example d=3, l=2).
    # 1. Stabilizer erasure weight bound: sum_{j<=N_b/16} C(N_b,j) 3^j < 2^{N_b/2} via (16/15)^16 * 45 < 256.
    assert F(16, 15)**16 * 45 < 256
    # 2. High-reliability pure loss vD <= 1/128 (D > 1) forces v < 1/128, hence p = v/(1+v) < 1/129.
    p_max = F(1, 129)
    assert p_max / (1 - p_max) == F(1, 128)
    # J = 1 (n = 8): Pr(B >= 1) <= 8 p < 8/129 < 1/10.
    assert 8 * p_max < F(1, 10)
    # J >= 2 (n = 8J >= 16): Z = bB > floor(bn/16) <=> B > n/16 => B >= 2 => B(B-1) >= B^2/2 > n^2/512.
    # Markov on B(B-1) gives Pr(B > n/16) <= 512 p^2 < 512/129^2 < 1/10.
    assert 512 * p_max * p_max < F(1, 10)
    # Direct exact binomial tail check for J = 1..20 at p = 1/129 (zero tolerance).
    for J in range(1, 21):
        n = 8 * J
        k_min = n // 16 + 1
        tail = sum(math.comb(n, k) * (p_max**k) * ((1 - p_max)**(n - k)) for k in range(k_min, n + 1))
        assert tail < F(1, 10)
    # Also verify m/J < 256 fallback to Theorem 1 at x = 1/128: e^{-0.1302 * 128} < 1e-7 < 1/10.
    assert exponential(-Iv(F(1302, 10000)) * 128) < F(1, 10**7)
    # 3. Appendix H ratio perturbation coefficient < 10.07 < 12 for u <= 1e-3:
    u_max = Iv(F(1, 1000))
    b_max = 2 * root(Iv(2)) * u_max
    denom = (1 - b_max) * (1 - b_max - 5 * u_max**4)
    ratio_bound = Iv(10) / denom
    assert ratio_bound < F(1007, 100)
    assert ratio_bound < 12
    # 4. Coprime CRT counterexample d=3, l=2: consecutive labels j = l*b0 + z in {0, 1} for b0=0
    # under Z_6 (Q = d*l = 6) give phases 1 and exp(2*pi*i/6) = 1/2 + i*sqrt(3)/2.
    # Exact cyclotomic coordinates (re, im_coeff_of_sqrt3) of (1/l) * sum_{z=0}^{l-1} exp(2*pi*i*z/6):
    d_crt, l_crt = 3, 2
    assert math.gcd(d_crt, l_crt) == 1
    z6_re = (F(1) + F(1, 2)) / l_crt
    z6_im_sqrt3 = (F(0) + F(1, 2)) / l_crt
    z6_mod_sq = z6_re**2 + 3 * z6_im_sqrt3**2
    assert z6_re == F(3, 4) and z6_im_sqrt3 == F(1, 4) and z6_mod_sq == F(3, 4) and z6_mod_sq > 0
    print("full high-reliability Thm 4 erasure checks (J=1..20) and auxiliary algebra checks OK")

def main():
    converse()
    lattice()
    benchmark()
    lagcheck(X,C)
    channels()
    weighted_lattice()
    for q in (3,5,7,11):
        plane_audit(q)
    pauli_audit()
    seed_audit()
    inverse_audit()
    weyl()
    noise_routes()
    analytic_checks()
    pair_bounds()
    normal_order()
    moment_codes()
    estimator()
    two_mode_heterodyne()
    filtered_ldl()
    lattice_with_auxiliary()
    composite_crt()
    sharing_checks()
    allocation()
    energy_audit()
    hetero_energy()
    certified_pairs = gkp_comparison(gevrey_moments())
    trial_certificates()
    a2_unconstrained_certificates()
    agn_converse_checks()
    hard_cutoff_checks()
    static_criterion_checks()
    separation_certificates(certified_pairs)
    full_regime_erasure_and_aux_checks()
    print("100% PASS")

if __name__=="__main__":
    main()
