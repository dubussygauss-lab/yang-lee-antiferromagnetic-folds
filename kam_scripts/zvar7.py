import sympy as sp
from zvar import Zpoly
a,z=sp.symbols('a z')
print("=== EXACT node test: is Sing = {F=F_a=F_z=0} nonempty? ===")
print("    node <=> a* is a common root of Res_z(F,F_z) and Res_z(F,F_a)\n")
for (L,N) in [(1,4),(2,4),(2,5),(2,6),(3,4)]:
    P,_,_=Zpoly(L,N); F=P.as_expr()
    R1=sp.factor(sp.resultant(F,sp.diff(F,z),z))
    R2=sp.factor(sp.resultant(F,sp.diff(F,a),z))
    G=sp.gcd(sp.Poly(R1,a),sp.Poly(R2,a)).as_expr()
    print(f"  L={L} N={N}:  gcd(Res_z(F,F_z), Res_z(F,F_a)) =")
    fac=sp.factor_list(sp.factor(G))[1]
    if not fac: print("      (constant -> NO nodes anywhere)")
    for f,e in fac:
        f=sp.expand(f)
        if not f.has(a): continue
        pol=sp.Poly(f,a); rr=[float(sp.N(r,12)) for r in pol.real_roots()]
        print(f"      [m{e}] {sp.factor(f)}   real roots: {[round(x,8) for x in rr]}")
