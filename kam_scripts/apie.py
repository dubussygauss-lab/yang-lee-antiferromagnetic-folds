import sympy as sp, mpmath as mp
a,z,lam=sp.symbols('a z lambda')
H=sp.Matrix([[a**2, sp.sqrt(2)*a, 1],[sp.sqrt(2)*a, a**2+1, sp.sqrt(2)*a],[1, sp.sqrt(2)*a, a**2]])
T=sp.expand(sp.diag(a,z,a*z**2)*H)
P=sp.expand(T.charpoly(lam).as_expr())
Q=sp.expand(a**3*z**2+(1-a**4)*z+a**3)
D=sp.factor(sp.discriminant(sp.Poly(P,lam)))
print("disc_lambda(P) factors:")
for f,e in sp.factor_list(D)[1]: print(f"   ({sp.factor(f)})^{e}")
R=sp.factor(sp.resultant(sp.Poly(sp.expand(sp.numer(sp.together(D))),z),sp.Poly(Q,z)))
print("\nResultant_z(disc_lambda P, Q) factors, roots in (0,1):")
for f,e in sp.factor_list(R)[1]:
    fe=sp.expand(f)
    if not fe.has(a) or sp.degree(fe,a)<1: continue
    good=[sp.N(r,15) for r in sp.Poly(fe,a).real_roots() if 0<sp.N(r)<1]
    if good: print(f"   {sp.factor(fe)} -> {good}    (1/sqrt2 = {float(1/2**0.5):.15f})")
