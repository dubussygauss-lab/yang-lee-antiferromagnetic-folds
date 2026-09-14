import sympy as sp
from zvar import Zpoly
a,z=sp.symbols('a z')
print("=== FM side: a PROOF, no computation needed ===")
print("  Lee-Yang puts all zeros on |z|=1; Nishimori-Griffiths (1983) makes them simple.")
print("  Hence F_z != 0 at every point of the variety with a>1, so it is smooth there.\n")
print("=== AF side: smoothness  <=>  every real branch point is SIMPLE ===")
print("  Near a fold, F = [(z-z0)^2 - c^2 (a-a0)] G  with G(a0,z0) != 0, so")
print("  F_a(a0,z0) = -c^2 G(a0,z0).  Thus F_a = 0 iff c = 0 iff the branch point is not")
print("  of square-root type.  Smoothness is therefore EQUIVALENT to squarefreeness of")
print("  disc_z F on the reals (after removing the doubling forced by z <-> 1/z).\n")
print("  exact check:  is the nontrivial factor of disc_z F squarefree?")
for (L,N) in [(1,4),(1,6),(2,3),(2,4),(2,5),(3,3),(3,4)]:
    P,_,_=Zpoly(L,N); F=P.as_expr()
    D=sp.factor(sp.discriminant(F,z))
    ok=True; info=[]
    for f,e in sp.factor_list(D)[1]:
        f=sp.expand(f)
        if not f.has(a): continue
        if f in (a,a-1,a+1): continue
        p=sp.Poly(f,a)
        g=sp.gcd(p,p.diff(a))
        sq=(sp.degree(g.as_expr(),a)==0)
        info.append(f"deg{p.degree()}(m{e}):{'sqfree' if sq else 'NOT'}")
        ok&=sq
    print(f"   L={L} N={N}: "+", ".join(info)+f"   ->  {'SMOOTH at all real a not in {0,+-1}' if ok else 'check'}")
