import sympy as sp, numpy as np
from zvar import Zpoly
a,z=sp.symbols('a z')
def newton_at_a0(L,N):
    P,_,_=Zpoly(L,N); F=sp.expand(P.as_expr())
    pts={}
    for (i,j),c in zip(sp.Poly(F,a,z).monoms(), sp.Poly(F,a,z).coeffs()):
        # i = exponent of a  (= number of ALIGNED bonds), j = exponent of z (= number of up spins)
        if j not in pts or i<pts[j][0]: pts[j]=(i,c)
        elif i==pts[j][0]: pts[j]=(i,pts[j][1])
    xs=sorted(pts); low=[(m,pts[m][0]) for m in xs]
    # lower convex hull of (m, c_m)
    hull=[]
    for p in low:
        while len(hull)>=2 and (hull[-1][1]-hull[-2][1])*(p[0]-hull[-1][0])>=(p[1]-hull[-1][1])*(hull[-1][0]-hull[-2][0]):
            hull.pop()
        hull.append(p)
    return F,low,hull,pts
for (L,N) in [(2,3),(2,4)]:
    F,low,hull,pts=newton_at_a0(L,N)
    print(f"=== L={L} N={N} :  c_m = min #aligned bonds with m up spins ===")
    print("   (m, c_m):", low)
    print("   lower hull vertices:", hull)
    print("   edges (slope = -exponent of a in z ~ a^mu):")
    for k in range(len(hull)-1):
        (m1,c1),(m2,c2)=hull[k],hull[k+1]
        slope=sp.Rational(c2-c1,m2-m1)
        # edge polynomial: terms of F on this edge
        terms=[]
        for m in range(m1,m2+1):
            if m in pts and pts[m][0]==c1+slope*(m-m1): terms.append((m-m1,pts[m][1]))
        pol=sum(c*sp.Symbol('u')**e for e,c in terms)
        rts=sp.Poly(pol,sp.Symbol('u')).all_roots() if sp.degree(pol,sp.Symbol('u'))>0 else []
        nre=sum(1 for r in rts if sp.im(sp.N(r,30))==0 and sp.re(sp.N(r,30))<0)
        print(f"     edge {hull[k]}->{hull[k+1]}  length {m2-m1}  slope {slope}")
        print(f"        edge poly: {sp.factor(pol)}")
        print(f"        roots: {[str(sp.N(r,8)) for r in rts]}   -> real negative: {nre}/{len(rts)}")
    print()
