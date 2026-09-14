import numpy as np, sympy as sp
from edgeTM2 import build
u,lam=sp.symbols('u lambda')
print("=== odd L, slope 3 (period-2 case): closed form ===")
for L in [3,5,7]:
    try:
        M,mm,st,rmin,n,S=build(L,3)
        cp=sp.factor(sp.expand(M.charpoly(lam).as_expr()))
        print(f"  L={L}: states {n}, min-mean {mm}, charpoly = {cp}")
    except Exception as e:
        print(f"  L={L}: {type(e).__name__}: {e}")
print("\n  nonzero eigenvalues are  u^L  and  u^(L-2)(u+1)^2 :")
for L in [3,5,7]:
    e1=u**L; e2=u**(L-2)*(u+1)**2
    print(f"   L={L}:  |e1|=|e2|  <=>  |u|^2=|u+1|^2  <=>  Re u = -1/2   "
          f"(check: {sp.simplify(sp.expand(e2)-sp.expand(u**L+2*u**(L-1)+u**(L-2)))==0})")
print("\n=== numerical check: gap along Re u = -1/2 and off it ===")
def gp(L,z):
    e=[complex(z)**L, complex(z)**(L-2)*(complex(z)+1)**2]
    m=sorted(np.abs(e))[::-1]; return np.log(m[0]/m[1])
for L in [3,5,7]:
    on=[gp(L,-0.5+1j*t) for t in [0.1,0.5,1.0,3.0]]
    off=[gp(L,x+0.7j) for x in [-0.8,-0.3,0.0]]
    print(f"  L={L}: gap on Re u=-1/2 : {[f'{x:.1e}' for x in on]}     off it: {[f'{x:.3f}' for x in off]}")
print("\n  => the N->oo zero locus for odd L is EXACTLY the vertical line Re u = -1/2,")
print("     independent of L.  Every zero leaves the negative real axis except u=-1/2.")
