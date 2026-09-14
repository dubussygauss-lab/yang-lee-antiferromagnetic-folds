import sympy as sp
a,z=sp.symbols('a z')
from zvar import Zpoly
print("=== Theorem 6: the outer factors G(a,2)=F(a,1) and G(a,-2)=(-1)^n F(a,-1) ===")
print("   L  N   G(a,2) factors / real roots        G(a,-2) factors / real roots")
for (L,N) in [(2,4),(3,4),(2,6),(4,4),(2,8)]:
    P,_,_=Zpoly(L,N); F=sp.expand(P.as_expr()); Ns=L*N; n=Ns//2; nE=(2*L-1)*N
    G2=sp.expand(F.subs(z,1)); Gm2=sp.expand((-1)**n*F.subs(z,-1))
    f2=[(sp.factor(f),e) for f,e in sp.factor_list(G2)[1]]
    fm=[(sp.factor(f),e) for f,e in sp.factor_list(Gm2)[1]]
    r2=[sp.N(r,8) for r in sp.Poly(G2,a).real_roots()]
    rm=[sp.N(r,8) for r in sp.Poly(Gm2,a).real_roots()]
    # predicted multiplicities
    m1=n; m2=N*(L-2)//2
    got_m1=sum(e for f,e in fm if sp.expand(f)==a-1); got_m2=sum(e for f,e in fm if sp.expand(f)==a+1)
    mult2=sum(e for f,e in f2 if sp.expand(f)==a+1)
    print(f"   {L}  {N}:  mult(a+1)={mult2} (pred N={N})  roots {set(r2)}")
    print(f"          G(a,-2): mult(a-1)={got_m1} (pred {m1}), mult(a+1)={got_m2} (pred {m2}), roots {set(rm)}")
    # positivity on (0,1)
    pos=all(sp.Poly(G2,a).eval(sp.Rational(k,20))>0 and sp.Poly(Gm2,a).eval(sp.Rational(k,20))>0 for k in range(1,20))
    print(f"          both > 0 on the grid k/20, k=1..19: {pos}")
