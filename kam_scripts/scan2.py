import numpy as np, itertools
from scipy.optimize import minimize
np.seterr(all='ignore')

def build(L,lat):
    cfg=np.array(list(itertools.product([1,-1],repeat=L)))
    row=np.array([sum(c[i]*c[(i+1)%L] for i in range(L)) for c in cfg])
    mag=cfg.sum(1); inter=cfg@cfg.T
    if lat=='tri': inter=inter+cfg@np.roll(cfg,-1,axis=1).T
    return row,mag,inter

CACHE={}
def T(L,a,z,lat):
    if (L,lat) not in CACHE: CACHE[(L,lat)]=build(L,lat)
    row,mag,inter=CACHE[(L,lat)]
    A=complex(a);Z=complex(z)
    return A**(inter/2.)*(A**(row/4.))[:,None]*(A**(row/4.))[None,:]*(Z**(mag/4.))[:,None]*(Z**(mag/4.))[None,:]

def resid(L,a,z,lat):
    m=np.sort(np.abs(np.linalg.eigvals(T(L,a,z,lat))))[::-1]
    if m[2]<=0 or m[1]<=0: return 1e9
    return np.log(m[0]/m[1])**2+np.log(m[0]/m[2])**2

def findT(L,a,lat,ng=7):
    seeds=[r*np.exp(1j*t) for r in np.geomspace(0.02,1.0,ng) for t in np.linspace(0.05,np.pi-0.05,ng)]
    out=[]
    for s0 in seeds:
        r=minimize(lambda v:resid(L,a,v[0]+1j*v[1],lat),[s0.real,s0.imag],
                   method='Nelder-Mead',options=dict(xatol=1e-12,fatol=1e-24,maxiter=1500,maxfev=1500))
        z=r.x[0]+1j*r.x[1]
        if r.fun<1e-18 and 1e-9<abs(z)<=1.0000001 and abs(z.imag)>1e-9:
            if not any(abs(z-w)<1e-6 for w in out): out.append(z)
    return out

print("=== T points (|l1|=|l2|=|l3|), counted inside |z|<=1 upper half-plane ===")
print("    (z -> 1/z and z -> conj(z) generate the rest)\n")
print(" lattice   a        L=4   representative z")
for lat in ['square','tri']:
    for a in [3.0,1.5,1.05,0.95,0.60,0.30,0.15]:
        w=findT(4,a,lat)
        rep = f"{w[0]:.5f}" if w else "-"
        print(f" {lat:8s} {a:6.3f}   {len(w):3d}   {rep}")
    print()
