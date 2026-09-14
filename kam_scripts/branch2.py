import numpy as np, time
from scipy.optimize import minimize
from fast2 import prep, top3
np.seterr(all='ignore')
# BUG FOUND in branch.py: f1=log|lam1/lam2| is >=0 by construction (sorted),
# so it never CHANGES sign -> sign-change detection can never fire. Use minima instead.

def R(L,a,z,lat='square'):
    m=top3(L,a,z,lat)
    if m[1]<=0 or m[2]<=0: return 1e9
    return np.log(m[0]/m[1])**2+np.log(m[0]/m[2])**2

def scanmin(L,a,X=8.0,nx=150,ny=80,lat='square'):
    x=np.linspace(-X,-1e-3,nx); y=np.linspace(1e-3,np.pi-1e-3,ny)
    G=np.empty((ny,nx))
    for i,yy in enumerate(y):
        for j,xx in enumerate(x): G[i,j]=R(L,a,np.exp(xx+1j*yy),lat)
    hits=[]
    for i in range(1,ny-1):
        for j in range(1,nx-1):
            if G[i,j]<=G[i-1:i+2,j-1:j+2].min():
                z0=np.exp(x[j]+1j*y[i])
                r=minimize(lambda v:R(L,a,v[0]+1j*v[1],lat),[z0.real,z0.imag],
                           method='Nelder-Mead',options=dict(xatol=1e-13,fatol=1e-26,maxfev=600))
                z=r.x[0]+1j*r.x[1]
                if r.fun<1e-18 and abs(z.imag)>1e-11 and 1e-9<abs(z)<1.0001:
                    if not any(abs(z-w)<1e-6*max(1,abs(z)) for w in hits): hits.append(z)
    return hits

print("=== sanity: does the grid-minimum scan recover the known L=4, a=0.30 T point? ===")
h=scanmin(4,0.30)
print("   found:", [f"{w:.6e}" for w in h], "   (known -1.420205e-02+1.422628e-03j)\n")

print("=== a-scan downward from a=0.99 : when does the FIRST T point appear? ===")
for L in [4,6]:
    print(f"  --- L={L} ---")
    for a in [0.99,0.95,0.90,0.85,0.80,0.75,0.70,0.65,0.60,0.50,0.40,0.30]:
        t0=time.time(); h=scanmin(L,a)
        h=sorted(h,key=lambda w:-abs(w))
        print(f"    a={a:5.2f}: {len(h):2d} T pt(s)  "
              +", ".join(f"{w:.4e}" for w in h[:3])+f"   [{time.time()-t0:.0f}s]")
