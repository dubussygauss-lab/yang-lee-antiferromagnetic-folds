import sympy as sp, mpmath as mp
from zvar import Zpoly
a,z=sp.symbols('a z')
mp.mp.dps=120
def cnt(F,av):
    co=[sp.N(c.subs(a,sp.Rational(av).limit_denominator(10**9)),120) for c in sp.Poly(F,z).all_coeffs()]
    r=mp.polyroots([mp.mpf(str(c)) for c in co],maxsteps=2000,extraprec=3000)
    return sum(1 for x in r if abs(mp.im(x))<mp.mpf(10)**(-30)*max(abs(x),1) and mp.re(x)<0)
print("   L  N   Ns    n(a=1-1e-5)  n(a=1e-2)  n(a=1e-3)  n(a=1e-4)   drop")
for (L,N) in [(2,3),(2,4),(2,5),(2,6),(2,7),(3,3),(3,4),(3,5),(4,3),(4,4)]:
    P,_,_=Zpoly(L,N); F=P.as_expr(); Ns=L*N
    try:
        n1=cnt(F,0.99999); ns=[cnt(F,x) for x in (1e-2,1e-3,1e-4)]
        print(f"   {L}  {N}  {Ns:3d}      {n1:3d}        {ns[0]:3d}       {ns[1]:3d}       {ns[2]:3d}      {n1-ns[-1]}",flush=True)
    except Exception as e:
        print(f"   {L}  {N}  {Ns:3d}   failed: {type(e).__name__}",flush=True)
