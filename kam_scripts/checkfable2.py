import sympy as sp, mpmath as mp, itertools
mp.mp.dps=120
a,z,x=sp.symbols('a z x')
from zvar import Zpoly
L,N=2,4
P,_,_=Zpoly(L,N); F=sp.expand(P.as_expr())
print("=== (i) MY ERROR: the 16 cusps were ANISOTROPIC (a_x,a_y,z) in C^3, not (a,z) in C^2 ===")
print("   isotropic:  F=F_z=F_zz=0 is 3 equations in 2 unknowns -> generically empty.")
g1=sp.factor(sp.resultant(F,sp.diff(F,z),z))
g2=sp.factor(sp.resultant(F,sp.diff(F,z,2),z))
G=sp.factor(sp.gcd(sp.Poly(g1,a),sp.Poly(g2,a)).as_expr())
print("   gcd(disc_z F, Res_z(F,F_zz)) =",G)
print("   factors:",[(sp.factor(f),e) for f,e in sp.factor_list(G)[1]])
print("\n=== (ii) the smoothness condition is F=F_z=F_a=0, NOT F=F_z=F_zz=0 ===")
R1=sp.factor(sp.resultant(F,sp.diff(F,z),z)); R2=sp.factor(sp.resultant(F,sp.diff(F,a),z))
S=sp.factor(sp.gcd(sp.Poly(R1,a),sp.Poly(R2,a)).as_expr())
print("   gcd(Res_z(F,F_z), Res_z(F,F_a)) factors:",[(sp.factor(f),e) for f,e in sp.factor_list(S)[1]])
print("\n=== (iii) second order near a=1:  z_k = -1 - sqrt(2|t|)x_k - |t| x_k^2 + O(|t|^{3/2}) ===")
def edges(L,N):
    E=[]
    for i in range(N):
        for j in range(L):
            if j+1<L: E.append(((i,j),(i,j+1)))
            E.append(((i,j),((i+1)%N,j)))
    return E
def matching_roots(L,N):
    E=edges(L,N); Ns=L*N; m=[]
    for r in range(len(E)+1):
        c=sum(1 for M in itertools.combinations(E,r) if len({v for e in M for v in e})==2*r)
        m.append(c)
        if c==0: break
    mu=sum((-1)**j*m[j]*x**(Ns-2*j) for j in range(len(m)))
    return [complex(sp.N(r,40)).real for r in sp.Poly(mu,x).all_roots()]
for (L,N) in [(2,4),(3,4)]:
    P,_,_=Zpoly(L,N); FF=sp.expand(P.as_expr()); co=sp.Poly(FF,z).all_coeffs()
    xs=sorted(matching_roots(L,N))
    for eps in [1e-3,1e-5]:
        av=sp.Rational(1)-sp.nsimplify(eps)
        c=[mp.mpf(str(sp.N(cc.subs(a,av),60))) for cc in co]
        r=sorted([mp.re(t) for t in mp.polyroots(c,maxsteps=2000,extraprec=2000)])
        p1=sorted([-1-mp.sqrt(2*eps)*xk for xk in xs])
        p2=sorted([-1-mp.sqrt(2*eps)*xk-mp.mpf(eps)*xk**2 for xk in xs])
        d1=max(abs(g-p) for g,p in zip(r,p1)); d2=max(abs(g-p) for g,p in zip(r,p2))
        print(f"   L={L} N={N} 1-a={eps:.0e}:  1st-order dev {float(d1):.3e}   2nd-order dev {float(d2):.3e}"
              f"   ratio {float(d1/d2):.1f}   (|t|^{{3/2}} = {eps**1.5:.1e})")
