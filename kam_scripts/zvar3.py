import sympy as sp, time
from zvar import Zpoly
a,z=sp.symbols('a z')
print("=== real branch points of disc_z(Ztilde), split by regime ===")
print("   L  N   deg_a  deg_z   AF roots 0<a<1                FM roots a>1")
res={}
for (L,N) in [(2,4),(2,5),(2,6),(3,4),(3,5),(4,3),(4,4)]:
    t0=time.time()
    try:
        P,Nb,Ns=Zpoly(L,N)
        D=sp.discriminant(P.as_expr(),z)
        rr=[]
        for f,e in sp.factor_list(sp.factor(D))[1]:
            if sp.degree(f,a)>=1:
                rr+= [sp.N(r,10) for r in sp.Poly(f,a).real_roots()]
        af=sorted(set(r for r in rr if 0<r<1)); fm=sorted(set(r for r in rr if r>1))
        res[(L,N)]=(af,fm)
        print(f"   {L}  {N}   {sp.degree(P.as_expr(),a):5d}  {sp.degree(P.as_expr(),z):5d}   "
              +(", ".join(f"{x:.7f}" for x in af) if af else "none").ljust(28)
              +(", ".join(f"{x:.7f}" for x in fm) if fm else "none")+f"   [{time.time()-t0:.0f}s]",flush=True)
    except Exception as ex:
        print(f"   {L}  {N}   failed: {type(ex).__name__}",flush=True)
print(f"\n   a_c(2D AF square) = sqrt(2)-1 = {float(sp.sqrt(2)-1):.7f}")
