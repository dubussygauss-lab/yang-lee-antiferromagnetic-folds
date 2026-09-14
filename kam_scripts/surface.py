import sympy as sp, numpy as np, time
from zvar import Zpoly
a,z=sp.symbols('a z')
L,N=2,4
P,_,_=Zpoly(L,N); F=sp.expand(P.as_expr())
m=int(sp.degree(F,a)); n=int(sp.degree(F,z))
print(f"=== the object itself: Ztilde(a,z)=0 for L={L}, N={N} ===")
print(f"   bidegree (deg_a, deg_z) = ({m},{n})   -> a COMPLEX CURVE in C^2")
print(f"   as a curve in P^1 x P^1: arithmetic genus (m-1)(n-1) = {(m-1)*(n-1)}")
print(f"   as a branched cover of the a-line: degree {n} (there are {n} zeros z for each a)")
t0=time.time(); D=sp.factor(sp.discriminant(F,z))
print(f"\n=== branch points: roots of disc_z(Ztilde)(a)   [{time.time()-t0:.0f}s] ===")
tot=0; simple=0
for f,e in sp.factor_list(D)[1]:
    f=sp.expand(f)
    if not f.has(a): continue
    d=int(sp.degree(f,a)); tot+=d*e
    rr=[sp.N(r,10) for r in sp.Poly(f,a).all_roots()]
    real=[r for r in rr if abs(sp.im(r))<1e-9]
    print(f"   factor deg {d}, multiplicity {e}: {sp.factor(f)}")
    print(f"      roots: {[str(r) for r in rr][:6]}{' ...' if len(rr)>6 else ''}   ({len(real)} real)")
print(f"\n   total branch-point count (with multiplicity) = {tot}")
