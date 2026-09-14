import sympy as sp, numpy as np
from zvar import Zpoly
a,z=sp.symbols('a z')
print("=== AF branch points: location in the z-plane, and node test ===")
for (L,N) in [(2,4),(2,6),(3,4),(4,4)]:
    P,_,_=Zpoly(L,N); F=P.as_expr()
    Fa=sp.diff(F,a); Fz=sp.diff(F,z)
    fF=sp.lambdify((a,z),F,'numpy'); fFa=sp.lambdify((a,z),Fa,'numpy'); fFz=sp.lambdify((a,z),Fz,'numpy')
    D=sp.factor(sp.discriminant(F,z)); roots=[]
    for f,e in sp.factor_list(D)[1]:
        f=sp.expand(f)
        if not f.has(a): continue
        pol=sp.Poly(f,a)
        if pol.degree()>=1: roots+=[float(sp.N(r,15)) for r in pol.real_roots()]
    af=sorted(set(round(r,10) for r in roots if 0<r<1))
    print(f"\n  L={L} N={N}:  AF branch points {af}")
    zc_coeffs=sp.Poly(F,z).all_coeffs()
    for av in af:
        co=[complex(sp.N(c.subs(a,sp.Float(av,20)),20)) for c in zc_coeffs]
        zr=np.roots(co)
        d,i,j=min(((abs(zr[i]-zr[j]),i,j) for i in range(len(zr)) for j in range(i+1,len(zr))))
        zc=0.5*(zr[i]+zr[j])
        v,va,vz=fF(av,zc),fFa(av,zc),fFz(av,zc)
        scale=max(abs(np.array(co)).max(),1.0)
        print(f"    a*={av:.8f}: colliding pair at z={zc:.7f}  |z|={abs(zc):.6f}"
              f"  arg/pi={np.angle(zc)/np.pi:.6f}  sep={d:.1e}")
        print(f"        |F|={abs(v)/scale:.2e}  |F_z|={abs(vz)/scale:.2e}  |F_a|={abs(va)/scale:.2e}"
              f"   -> {'NODE' if abs(va)/scale<1e-8 else 'branch pt (F_a != 0), NOT a node'}")
