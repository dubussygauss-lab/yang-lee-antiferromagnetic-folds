import sympy as sp
a,z,lam,L=sp.symbols('a z lambda L')
H=sp.Matrix([[a**2, sp.sqrt(2)*a, 1],[sp.sqrt(2)*a, a**2+1, sp.sqrt(2)*a],[1, sp.sqrt(2)*a, a**2]])
T=sp.expand(sp.diag(a,z,a*z**2)*H)
P=sp.expand(T.charpoly(lam).as_expr()); tr=sp.expand(T.trace()); lamR=z*(a**2-1)
PL=sp.diff(P,lam).subs(lam,L); PA=sp.diff(P,a).subs(lam,L); PZ=sp.diff(P,z).subs(lam,L)
La=-PA/PL; Lz=-PZ/PL
v=a**2*lamR**3/L; u=tr-L
def D(E,var,Lp): return sp.diff(E,var)+sp.diff(E,L)*Lp
va,vz=D(v,a,La),D(v,z,Lz); ua,uz=D(u,a,La),D(u,z,Lz)
A=2*v*sp.diff(lamR,a)/lamR-va; B=2*v*sp.diff(lamR,z)/lamR-vz
X=2*uz*v-u*vz; Y=2*ua*v-u*va
Knum=sp.numer(sp.together(sp.expand(A*X-B*Y)))
Ksub=sp.factor(sp.expand(Knum.subs(L,a**2*lamR)))
print("K on the curve — factors:")
core=1
for f,e in sp.factor_list(Ksub)[1]:
    fe=sp.expand(f); print(f"   ({sp.factor(fe)})^{e}")
    if fe in (a,z,a-1,a+1,z-1,z+1) or not (fe.has(a) or fe.has(z)): continue
    core*=fe
E=sp.expand(a**3*z**2-a**4*z+z+a**3)
R=sp.factor(sp.resultant(sp.Poly(sp.expand(core),z),sp.Poly(E,z)))
print("\nResultant_z(core, equimodular):"); print("  ",R)
print("\nreal roots in (0,1):")
found=False
for f,e in sp.factor_list(R)[1]:
    fe=sp.expand(f)
    if not fe.has(a) or sp.degree(fe,a)<1: continue
    good=[sp.N(r,12) for r in sp.Poly(fe,a).real_roots() if 0<sp.N(r)<1]
    print(f"   {sp.factor(fe)} (deg {sp.degree(fe,a)}): {good if good else 'NONE'}")
    if good: found=True
print("\n  {rho=0} cap {J=0} meets a in (0,1)? ->", found)
