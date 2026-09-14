import sympy as sp
a,z,lam=sp.symbols('a z lambda',positive=False)
H=sp.Matrix([[a**2, sp.sqrt(2)*a, 1],[sp.sqrt(2)*a, a**2+1, sp.sqrt(2)*a],[1, sp.sqrt(2)*a, a**2]])
T=sp.expand(sp.diag(a,z,a*z**2)*H)
P=sp.expand(T.charpoly(lam).as_expr()); tr=sp.expand(T.trace())
lamR=z*(a**2-1)
# rho = 1/2 log lam3 - 1/2 log lamR - log a      (from det: |lc|^2 lam3 = a^2 lamR^3)
# cosT = (tr - lam3)/(2|lc|),  |lc| = sqrt(a^2 lamR^3/lam3)
lam3=sp.Function('L')(a,z)
Pa=sp.diff(P,a).subs(lam,lam3); Pz=sp.diff(P,z).subs(lam,lam3); Pl=sp.diff(P,lam).subs(lam,lam3)
L_a=-Pa/Pl; L_z=-Pz/Pl
rho=sp.Rational(1,2)*sp.log(lam3)-sp.Rational(1,2)*sp.log(lamR)-sp.log(a)
M2=a**2*lamR**3/lam3
C=(tr-lam3)/(2*sp.sqrt(M2))
def dd(expr,var,Lp):
    return sp.diff(expr,var)+sp.diff(expr,lam3)*Lp
rho_a=sp.simplify(dd(rho,a,L_a)); rho_z=sp.simplify(dd(rho,z,L_z))
C_a=sp.simplify(dd(C,a,L_a));     C_z=sp.simplify(dd(C,z,L_z))
K=sp.simplify(rho_a*C_z-rho_z*C_a)       #  J=0  <=>  K=0
Knum=sp.numer(sp.together(K))
# on the equimodular curve lam3 = a^2 lamR
Ksub=sp.expand(Knum.subs(lam3, a**2*lamR))
Ksub=sp.factor(sp.numer(sp.together(sp.simplify(Ksub))))
E=sp.expand(a**3*z**2-a**4*z+z+a**3)     # equimodular curve
print("K on the curve, factored:"); print(" ",Ksub)
R=sp.factor(sp.resultant(sp.Poly(Ksub,z),sp.Poly(E,z)))
print("\nResultant_z(K, E) =",R)
print("\nreal roots in (0,1):")
for f,e in sp.factor_list(R)[1]:
    f=sp.expand(f)
    if not f.has(a) or sp.degree(f,a)<1: continue
    rr=[sp.N(r,12) for r in sp.Poly(f,a).real_roots()]
    good=[r for r in rr if 0<r<1]
    print(f"   factor {sp.factor(f)} (deg {sp.degree(f,a)}): roots in (0,1) -> {good if good else 'NONE'}")
