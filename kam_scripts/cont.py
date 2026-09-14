import numpy as np, itertools, time
from scipy.optimize import minimize
np.seterr(all='ignore')
CACHE={}
def build(L,lat):
    cfg=np.array(list(itertools.product([1,-1],repeat=L)))
    row=np.array([sum(c[i]*c[(i+1)%L] for i in range(L)) for c in cfg])
    return row,cfg.sum(1),(cfg@cfg.T)+(cfg@np.roll(cfg,-1,axis=1).T if lat=='tri' else 0)
def T(L,a,z,lat='square'):
    if (L,lat) not in CACHE: CACHE[(L,lat)]=build(L,lat)
    row,mag,inter=CACHE[(L,lat)]; A=complex(a); Z=complex(z)
    return A**(inter/2.)*(A**(row/4.))[:,None]*(A**(row/4.))[None,:]*(Z**(mag/4.))[:,None]*(Z**(mag/4.))[None,:]
def resid(L,a,z,lat='square'):
    m=np.sort(np.abs(np.linalg.eigvals(T(L,a,z,lat))))[::-1]
    if m[2]<=0 or m[1]<=0: return 1e9
    return np.log(m[0]/m[1])**2+np.log(m[0]/m[2])**2
def refine(L,a,z0,lat='square'):
    r=minimize(lambda v:resid(L,a,v[0]+1j*v[1],lat),[z0.real,z0.imag],
               method='Nelder-Mead',options=dict(xatol=1e-13,fatol=1e-26,maxiter=800,maxfev=800))
    return r.x[0]+1j*r.x[1], r.fun
def seedT(L,lat='square',a=0.30):
    best=(None,1e9)
    for r in np.geomspace(1e-3,0.5,9):
        for t in np.linspace(0.02,np.pi-0.02,9):
            z,f=refine(L,a,r*np.exp(1j*t),lat)
            if f<best[1] and abs(z.imag)>1e-12 and 1e-10<abs(z)<1: best=(z,f)
    return best

print("=== continuation of the T point in a  (square cylinder) ===")
print("    start at a=0.30, walk a upward until the triple degeneracy dies\n")
res={}
for L in [2,3,4,5,6]:
    t0=time.time(); z,f=seedT(L)
    if z is None or f>1e-18:
        print(f"  L={L}: no clean T point at a=0.30 (best res {f:.1e})"); continue
    a=0.30; step=0.01; last=a; traj=[(a,z)]
    while step>1e-5 and a<1.2:
        z2,f2=refine(L,a+step,z)
        if f2<1e-18 and abs(z2.imag)>1e-13:
            a+=step; z=z2; traj.append((a,z))
        else:
            step/=2
    res[L]=a
    print(f"  L={L}:  a*={a:.5f}   T point at a=0.30: z={traj[0][1]:.6e}"
          f"   at a*: z={z:.6e}   [{time.time()-t0:.0f}s]")

print(f"\n  a_c (2D AF square, thermodynamic limit) = sqrt(2)-1 = {np.sqrt(2)-1:.5f}")
ev=[(L,res[L]) for L in sorted(res) if L%2==0]
od=[(L,res[L]) for L in sorted(res) if L%2==1]
print("  even L:", ev)
print("  odd  L:", od)
if len(ev)>=2:
    (L1,a1),(L2,a2)=ev[-2],ev[-1]
    print(f"  crude 1/L extrapolation from even L={L1},{L2}: "
          f"a*(inf) ~ {(a2*L2-a1*L1)/(L2-L1):.5f}")
