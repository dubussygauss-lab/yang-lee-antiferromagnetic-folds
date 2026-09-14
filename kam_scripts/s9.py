import numpy as np, time
from scipy.optimize import minimize
from fast2 import prep, top3
np.seterr(all='ignore')
def R(L,a,z,lat='square'):
    m=top3(L,a,z,lat)
    if m[1]<=0 or m[2]<=0: return 1e9
    return np.log(m[0]/m[1])**2+np.log(m[0]/m[2])**2
def scanmin2(L,a,X=8.0,nx=130,ny=70,lat='square'):
    """y-grid CONCENTRATED near arg z = pi : near threshold the conjugate pair
       collides on the negative real axis, so it hides in the last row of a uniform grid."""
    x=np.linspace(-X,-1e-3,nx)
    y=np.pi-np.geomspace(1e-7,np.pi-1e-3,ny)
    G=np.empty((ny,nx))
    for i,yy in enumerate(y):
        for j,xx in enumerate(x): G[i,j]=R(L,a,np.exp(xx+1j*yy),lat)
    hits=[]
    for i in range(1,ny-1):
        for j in range(1,nx-1):
            if G[i,j]<=G[i-1:i+2,j-1:j+2].min():
                z0=np.exp(x[j]+1j*y[i])
                r=minimize(lambda v:R(L,a,v[0]+1j*v[1],lat),[z0.real,z0.imag],
                           method='Nelder-Mead',options=dict(xatol=1e-14,fatol=1e-28,maxfev=700))
                z=r.x[0]+1j*r.x[1]
                if r.fun<1e-18 and abs(z.imag)>1e-13 and 1e-9<abs(z)<1.0001:
                    if not any(abs(z-w)<1e-7*max(1,abs(z)) for w in hits): hits.append(z)
    return hits
print("=== re-check with a y-grid concentrated at arg z -> pi ===",flush=True)
for L,alist in [(4,[0.70,0.68,0.66]),(6,[0.76,0.74,0.73]),(8,[0.85,0.80,0.76,0.70])]:
    for a in alist:
        t0=time.time(); h=scanmin2(L,a)
        print(f"   L={L} a={a:.2f}: {len(h)} T pt(s)  "
              +", ".join(f"{w:.4e}" for w in sorted(h,key=lambda w:-abs(w))[:2])
              +f"   [{time.time()-t0:.0f}s]",flush=True)
