import numpy as np, sympy as sp
from zvar import Zpoly
a,z=sp.symbols('a z')
np.seterr(all='ignore')
print("=== count of REAL NEGATIVE zeros of Ztilde(a,.) vs a  (AF side) ===")
print("    a->1 : Ztilde(1,z)=(1+z)^Ns  -> ALL Ns zeros real negative")
print("    a->0 : leading term ~ (#ground states) z^(Ns/2)  -> half to 0, half to infinity\n")
for (L,N) in [(1,4),(1,6),(2,3),(2,4),(2,5),(2,6),(3,3),(3,4)]:
    P,_,_=Zpoly(L,N); F=P.as_expr(); Ns=L*N
    co=sp.Poly(F,z).all_coeffs()
    f=[sp.lambdify(a,c,'numpy') for c in co]
    row=[]
    for av in [0.999,0.9,0.7,0.5,0.4627,0.4,0.3,0.1,0.01]:
        cc=np.array([float(x(av)) for x in f])
        r=np.roots(cc)
        sc=np.abs(r).max()
        nre=int(np.sum((np.abs(r.imag)<1e-7*np.maximum(np.abs(r),1e-12)) & (r.real<0)))
        row.append((av,nre))
    print(f"  L={L} N={N} (deg_z={Ns}): "+"  ".join(f"a={x:.4g}:{n}" for x,n in row))
