import sympy as sp, time
from zvar import Zpoly
a,z=sp.symbols('a z')
print("=== branch points of the zero variety: disc_z(Ztilde)(a)=0 ===")
print("    (a-values where two partition-function zeros COLLIDE in the z-plane)\n")
for (L,N) in [(1,4),(1,6),(2,3),(2,4),(3,3)]:
    t0=time.time(); P,Nb,Ns=Zpoly(L,N)
    D=sp.factor(sp.discriminant(P.as_expr(),z))
    fl=sp.factor_list(D)[1]
    print(f"  L={L} N={N}  (deg_a={sp.degree(P.as_expr(),a)}, deg_z={sp.degree(P.as_expr(),z)})"
          f"   [{time.time()-t0:.1f}s]")
    realroots=[]
    for f,e in fl:
        fa=sp.Poly(f,a)
        rr=[r for r in sp.Poly(f,a).real_roots()]
        tag=f"[m{e}] deg{sp.degree(f,a)}"
        print(f"     {tag}  real roots: "+(", ".join(f"{sp.N(r,8)}" for r in rr) if rr else "none"))
        realroots+=[sp.N(r,12) for r in rr]
    af=[r for r in realroots if 0<r<1]; fm=[r for r in realroots if r>1]
    print(f"     ==> real roots with 0<a<1 (AF): {len(af)}   with a>1 (FM): {len(fm)}\n")
