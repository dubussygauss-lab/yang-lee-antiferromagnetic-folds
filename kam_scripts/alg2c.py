import sympy as sp, itertools, pickle
al,ze,mu,a,z = sp.symbols('alpha zeta mu a z')
cfg=list(itertools.product([1,-1],repeat=2))
row=lambda c: c[0]*c[1]
T=sp.Matrix(4,4, lambda i,j: al**(sp.Rational(sum(cfg[i][m]*cfg[j][m] for m in range(2)),1)
        +sp.Rational(row(cfg[i])+row(cfg[j]),2))*ze**sp.Rational(sum(cfg[i])+sum(cfg[j]),2))
T2=sp.expand(T*al**2*ze**2)
ch=sp.expand(sp.det(sp.eye(4)*mu-T2))
D=sp.expand(sp.discriminant(ch,mu)*al**8)
fl=sp.factor_list(D)
big=None
print("=== L=2 discriminant factors ===")
for f,e in fl[1]:
    if sp.degree(f,al)<=4 and sp.degree(f,ze)<=4: print(f"   [mult {e}]  {f}")
    else: big=f; print(f"   [mult {e}]  big: deg_al={sp.degree(f,al)}, deg_ze={sp.degree(f,ze)}")
Q=sp.Poly(sp.expand(big),al,ze)
ok=all(i%2==0 and j%2==0 for i,j in Q.monoms())
print("   big factor even in both -> polynomial in (a,z)?", ok)
F=sp.expand(sum(co*a**(i//2)*z**(j//2) for (i,j),co in zip(Q.monoms(),Q.coeffs())))
print("\n   F(a,z) factored:", sp.factor(F))
pickle.dump(sp.srepr(F),open('F.pkl','wb'))
print("\n   degree in a:",sp.degree(F,a)," in z:",sp.degree(F,z))
print("   F(a=1,z) =", sp.factor(F.subs(a,1)))
print("   F(a,z=-1) =", sp.factor(F.subs(z,-1)))
