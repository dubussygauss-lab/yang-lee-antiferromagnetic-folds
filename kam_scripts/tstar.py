import numpy as np, itertools
from scipy.optimize import fsolve
def Tmat(L,a,z):
    C=np.array(list(itertools.product([1,-1],repeat=L)))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=(C==1).sum(1); inter=(C[:,None,:]==C[None,:,:]).sum(2)
    return (a**(inter+intra[None,:]))*(z**up[None,:])
def evs(L,a,z): return np.linalg.eigvals(Tmat(L,a,z))
L=4
a0,w0=0.488491,-8.604654
z0=(w0-np.sqrt(w0**2-4))/2      # |z|<1 branch
print(f"claimed T* : a={a0}, w={w0}  ->  z={z0:.9f}")
ev=evs(L,a0,z0); m=np.sort(np.abs(ev))[::-1]
print(f"  top moduli / lambda_R:  {[round(x/m[0],6) for x in m[:6]]}")
re=[e for e in ev if abs(e.imag)<1e-9]; cx=[e for e in ev if e.imag>1e-9]
print(f"  real eigenvalues: {[round(e.real,6) for e in sorted(re,key=lambda t:-abs(t))[:3]]}")
print(f"  conjugate pairs (upper half): {[(round(e.real,6),round(e.imag,6),round(abs(e),6)) for e in sorted(cx,key=lambda t:-abs(t))[:3]]}")
# refine: solve |lamR| = |pair1| = |pair2|
def F(v):
    a,w=v; z=(w-np.sqrt(w**2-4))/2
    e=evs(L,a,z); mm=np.sort(np.abs(e))[::-1]
    return [np.log(mm[0]/mm[2]), np.log(mm[0]/mm[4])]
sol=fsolve(F,[a0,w0],full_output=True,xtol=1e-13)
print(f"\n  refined solution of |l1|=|l3|=|l5| : a={sol[0][0]:.9f}, w={sol[0][1]:.9f}, residual {np.max(np.abs(F(sol[0]))):.2e}")
av,wv=sol[0]; zv=(wv-np.sqrt(wv**2-4))/2
e=evs(L,av,zv); mm=np.sort(np.abs(e))[::-1]
print(f"  moduli ratios there: {[round(x/mm[0],8) for x in mm[:6]]}")
