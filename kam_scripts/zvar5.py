import sympy as sp
from zvar import Zpoly
a,z=sp.symbols('a z')
print("=== characterise the AF branch points: where in the z-plane, and are they NODES? ===")
for (L,N) in [(2,4),(2,6),(3,4),(4,4)]:
    P,_,_=Zpoly(L,N); F=P.as_expr()
    D=sp.factor(sp.discriminant(F,z))
    roots=[]
    for f,e in sp.factor_list(D)[1]:
        f=sp.expand(f)
        if not f.has(a): continue
        pol=sp.Poly(f,a)
        if pol.degree()<1: continue
        roots+=[r for r in pol.real_roots()]
    af=[r for r in roots if 0<sp.N(r)<1]
    print(f"\n  L={L} N={N}:")
    for r in af:
        av=complex(sp.N(r,30))
        # double root in z
        import numpy as np
        co=[complex(sp.N(c.subs(a,sp.N(r,30)),30)) for c in sp.Poly(F,z).all_coeffs()]
        zr=np.roots(co)
        # find the closest pair
        best=None
        for i in range(len(zr)):
            for j in range(i+1,len(zr)):
                d=abs(zr[i]-zr[j])
                if best is None or d<best[0]: best=(d,zr[i],zr[j])
        zc=0.5*(best[1]+best[2])
        Fa=complex(sp.N(sp.diff(F,a).subs({a:sp.N(r,30),z:sp.nsimplify(0)+sp.Float(zc.real,25)+sp.I*sp.Float(zc.imag,25)}),25))
        Fz=complex(sp.N(sp.diff(F,z).subs({a:sp.N(r,30),z:sp.Float(zc.real,25)+sp.I*sp.Float(zc.imag,25)}),25))
        Fv=complex(sp.N(F.subs({a:sp.N(r,30),z:sp.Float(zc.real,25)+sp.I*sp.Float(zc.imag,25)}),25))
        sc=max(abs(complex(sp.N(c,25))) for c in sp.Poly(F,z).all_coeffs()[:1]+[sp.Integer(1)])
        print(f"    a*={float(sp.N(r,12)):.8f}   colliding zeros at z={zc:.8f}  (|z|={abs(zc):.6f},"
              f" arg/pi={np.angle(zc)/np.pi:.6f})")
        print(f"        pair separation {best[0]:.2e} | F={abs(Fv):.2e}  F_z={abs(Fz):.2e}  F_a={abs(Fa):.2e}"
              f"   -> {'NODE (self-intersection)' if abs(Fa)<1e-6*max(1,abs(Fv)+1) else 'branch point (vertical tangent), not a node'}")
