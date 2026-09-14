import sympy as sp, itertools
al,ze,mu,a,z = sp.symbols('alpha zeta mu a z')
def T_strip(L):
    cfg=list(itertools.product([1,-1],repeat=L))
    row=lambda c: sum(c[i]*c[i+1] for i in range(L-1))
    return sp.Matrix(len(cfg),len(cfg), lambda i,j:
        al**(sp.Rational(sum(cfg[i][m]*cfg[j][m] for m in range(L)),1)
             +sp.Rational(row(cfg[i])+row(cfg[j]),2))
      * ze**sp.Rational(sum(cfg[i])+sum(cfg[j]),2)), cfg

L=2
T,cfg=T_strip(L); n=len(cfg)
T2=sp.expand(T*al**L*ze**L)
ch=sp.expand(sp.det(sp.eye(n)*mu-T2))
D=sp.simplify(sp.discriminant(ch,mu)*al**8)
Dp=sp.Poly(sp.expand(D),al,ze)
fl=sp.factor_list(Dp.as_expr())
print("=== L=2 : factors of the eigenvalue-degeneracy (discriminant) locus ===")
big=None
for f,e in fl[1]:
    fs=sp.simplify(f)
    if sp.degree(fs,al)<=4 and sp.degree(fs,ze)<=4: print(f"   [mult {e}]  {sp.factor(fs)}")
    else: big=fs; print(f"   [mult {e}]  <big factor, deg_alpha={sp.degree(fs,al)}, deg_zeta={sp.degree(fs,ze)}>")
# convert big factor to (a,z)
Q=sp.Poly(sp.expand(big),al,ze)
terms={}
ok=True
for (i,j),co in Q.terms_gens() if False else zip(Q.monoms(),Q.coeffs()):
    if i%2 or j%2: ok=False; break
    terms[(i//2,j//2)]=co
print(f"\n   big factor is a polynomial in (a,z)? {ok}")
if ok:
    F=sum(co*a**i*z**j for (i,j),co in terms.items())
    F=sp.factor(sp.expand(F))
    print("   F(a,z) =", F)
    Fe=sp.expand(F)
    print("\n=== singular points of F(a,z)=0 :  F=F_a=F_z=0 ===")
    sols=sp.solve([Fe, sp.diff(Fe,a), sp.diff(Fe,z)],[a,z],dict=True)
    for s in sols: print("   ", s)
