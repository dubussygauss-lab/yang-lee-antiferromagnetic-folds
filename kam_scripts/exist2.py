import numpy as np, sympy as sp, mpmath as mp
from zvar import Zpoly
a,z=sp.symbols('a z')
mp.mp.dps=60
def count_real_neg(F,av,dps=60):
    co=[sp.N(c.subs(a,sp.Rational(av).limit_denominator(10**6)),dps) for c in sp.Poly(F,z).all_coeffs()]
    r=mp.polyroots([mp.mpf(str(c)) for c in co],maxsteps=200,extraprec=400)
    n=0
    for x in r:
        if abs(mp.im(x))<mp.mpf(10)**(-dps//3)*max(abs(x),1) and mp.re(x)<0: n+=1
    return n,len(r)
print("=== high-precision count of real-negative zeros: a near 1 and a near 0 ===")
print("   L  N   Ns   n(a=0.99999)   n(a=1e-6)   drop")
for (L,N) in [(1,4),(1,6),(2,3),(2,4),(2,5),(2,6),(2,7),(3,3),(3,4),(3,5),(4,3),(4,4)]:
    P,_,_=Zpoly(L,N); F=P.as_expr(); Ns=L*N
    n1,_=count_real_neg(F,0.99999)
    n0,_=count_real_neg(F,1e-6)
    print(f"   {L}  {N}  {Ns:3d}      {n1:3d}          {n0:3d}       {n1-n0}")
