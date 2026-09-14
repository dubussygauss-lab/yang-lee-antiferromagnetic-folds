import sympy as sp, time
from zvar import Zpoly
a,z=sp.symbols('a z')
def branch_roots(L,N):
    P,_,_=Zpoly(L,N)
    D=sp.factor(sp.discriminant(P.as_expr(),z))
    rr=[]
    for f,e in sp.factor_list(D)[1]:
        f=sp.expand(f)
        if not f.has(a): continue
        try: pol=sp.Poly(f,a)
        except Exception: continue
        if pol.degree()<1: continue
        for r in pol.real_roots():
            rr.append(float(sp.N(r,12)))
    return sorted(set(round(x,9) for x in rr)), int(sp.degree(P.as_expr(),a)), int(sp.degree(P.as_expr(),z))
print("   L  N   deg_a deg_z   AF (0<a<1)                      FM (a>1)")
for (L,N) in [(2,4),(2,5),(2,6),(3,4),(2,7),(3,5),(4,3),(4,4)]:
    t0=time.time()
    try:
        rr,da,dz=branch_roots(L,N)
        af=[x for x in rr if 0<x<1]; fm=[x for x in rr if x>1]
        print(f"   {L}  {N}   {da:4d} {dz:4d}   "
              +(", ".join(f"{x:.7f}" for x in af) if af else "none").ljust(32)
              +(", ".join(f"{x:.7f}" for x in fm) if fm else "none")+f"   [{time.time()-t0:.0f}s]",flush=True)
    except Exception as ex:
        print(f"   {L}  {N}   ERROR {type(ex).__name__}: {ex}",flush=True)
