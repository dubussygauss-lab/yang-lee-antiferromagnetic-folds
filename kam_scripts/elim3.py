import sympy as sp
a,z,lam=sp.symbols('a z lambda')
H=sp.Matrix([[a**2, sp.sqrt(2)*a, 1],[sp.sqrt(2)*a, a**2+1, sp.sqrt(2)*a],[1, sp.sqrt(2)*a, a**2]])
T=sp.expand(sp.diag(a,z,a*z**2)*H)
P=sp.expand(T.charpoly(lam).as_expr()); tr=sp.expand(T.trace()); lamR=z*(a**2-1)
l=sp.Function('l')(a,z)
Pl=sp.diff(P,lam).subs(lam,l)
l_a=-sp.diff(P,a).subs(lam,l)/Pl; l_z=-sp.diff(P,z).subs(lam,l)/Pl
v=a**2*lamR**3/l; u=tr-l                      # |lc|^2 = v ,  2Re lc = u
def D(E,var,lp): return sp.diff(E,var)+sp.diff(E,l)*lp
va,vz=D(v,a,l_a),D(v,z,l_z); ua,uz=D(u,a,l_a),D(u,z,l_z)
lRa,lRz=sp.diff(lamR,a),sp.diff(lamR,z)
A=2*v*lRa/lamR-va;  B=2*v*lRz/lamR-vz         # = 2 v rho_a , 2 v rho_z
X=2*uz*v-u*vz;      Y=2*ua*v-u*va             # = 4 v^{3/2} Q_z , Q_a
Kexpr=sp.together(A*X-B*Y)
Knum=sp.numer(Kexpr)
Ksub=sp.expand(Knum.subs(l,a**2*lamR))        # on the equimodular curve
Ksub=sp.factor(Ksub)
E=sp.expand(a**3*z**2-a**4*z+z+a**3)
print("K restricted to the curve, factors:")
for f,e in sp.factor_list(Ksub)[1]: print(f"   ({sp.factor(f)})^{e}")
core=1
for f,e in sp.factor_list(Ksub)[1]:
    f=sp.expand(f)
    if f in (a,z,a-1,a+1,a**2-1,z-1,z+1) or not (f.has(a) or f.has(z)): continue
    core*=f
R=sp.factor(sp.resultant(sp.Poly(sp.expand(core),z),sp.Poly(E,z)))
print("\nResultant_z(core(K), equimodular) =",R)
print("\nreal roots in (0,1):")
found=False
for f,e in sp.factor_list(R)[1]:
    f=sp.expand(f)
    if not f.has(a) or sp.degree(f,a)<1: continue
    good=[sp.N(r,12) for r in sp.Poly(f,a).real_roots() if 0<sp.N(r)<1]
    print(f"   {sp.factor(f)} (deg {sp.degree(f,a)}): {good if good else 'NONE in (0,1)'}")
    if good: found=True
print("\n  => {rho=0} cap {J=0} meets a in (0,1):", found)
