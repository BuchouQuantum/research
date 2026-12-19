"""Coefficient comparison with https://github.com/pierrevanhove/AllLoopSunset/blob/ea80b8349b0e9be3efff9a0b81632b4b5ca15440/four_dimensions_results.txt#L5-L8
Vanhove's Maple table (Git blob 72c521e8641347b84bc857548c160298307cc70d).
Transcribed into ordinary-derivative coefficients, zeta(2), zeta(3), zeta(4).
The second side is generated from the submitted script's Bessel recurrences.
"""
import sys
from pathlib import Path
sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
import dim_shift_4d as b
from sympy import Rational as Q, expand, simplify
from sympy.functions.combinatorial.numbers import stirling
t,e,z,w,h = b.t,b.eps,b.z2,b.z3,b.z4
p=6*z
prior = {
  3: ([(t**3+6*t**2-72*t-256)/288,
       (3*t**4+50*t**3-1344*t**2+1920*t+4096)/288,
       t*(t-4)*(t-16)*(t**2+40*t+64)/288],
      (71*t**2+18*t+6102)/216+(23-t)*p/12-2*w,
      2/e**3+(23-t)/3/e**2+(630+18*p+t*(t-54))/36/e),
  4: ([(t**4+72*t**3+1260*t**2-25060*t-465)/17280,
       7*t**5/17280+229*t**4/5760+23*t**3/480-7333*t**2/432+20209*t/384+Q(18685,384),
       t**6/2880+t**5/27-619*t**4/2880-785*t**3/36+238991*t**2/1728+1133*t/16-Q(6575,64),
       t*(t-1)*(t-25)*(t-9)*(t**3+145*t**2+3505*t+3945)/17280],
      -Q(790625,5184)+5*(28-t)*w/9+71*t**3/2304+5*(-12*p+995)*t**2/5184+5*(84*p+4561)*t/576-15*h-4565*p/432,
      -Q(5,2)/e**4+(5*t/12-Q(35,3))/e**3+(-Q(4565,144)-5*p/6-5*t**2/144+35*t/16)/e**2+
      (605*t/96-175*t**2/864+t**3/576-Q(58345,864)+5*t*p/36-35*p/9+10*w/3)/e)
}
for L,(ordinary,local,poles) in prior.items():
    c,q,_=b.derive_J_n(L+1)
    delta=expand(b.derive_Delta_n(L+1)).subs(z**2,Q(5,2)*h)
    dc=[simplify(sum(t**k*c[j]*stirling(j,k,kind=2) for j in range(k,L))-ordinary[k]) for k in range(L)]
    dp=simplify(delta.coeff(e,0)+q-local)
    du=[simplify(expand(delta-poles).coeff(e,-k)) for k in range(1,L+1)]
    print(f"L={L}: ordinary derivative residuals {dc}, local residual {dp}, pole residuals {du}")
    assert all(x==0 for x in dc+[dp]+du)
