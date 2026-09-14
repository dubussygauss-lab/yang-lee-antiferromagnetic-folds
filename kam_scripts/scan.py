import numpy as np
from tm2d import transfer
from scipy.optimize import minimize
np.seterr(all='ignore')

def mods(L,a,z,lat): 
    return np.sort(np.abs(np.linalg.eigvals(transfer(L,a,z,lat))))[::-1]
def resid(L,a,z,lat):
    m=mods(L,a,z,lat)
    if m[2]<=0: return 1e9
    return (np.log(m[0]/m[1]))**2+(np.log(m[0]/m[2]))**2

def find_all_T(L,a,lat='square',R=3.0,ng=13):
    seeds=[r*np.exp(1j*t) for r in np.geomspace(1/R,1,ng//2+1) for t in np.linspace(0.02,np.pi-0.02,ng)]
    found=[]
    for s0 in seeds:
        f=lambda v: resid(L,a,v[0]+1j*v[1],lat)
        r=minimize(f,[s0.real,s0.imag],method='Nelder-Mead',
                   options=dict(xatol=1e-13,fatol=1e-26,maxiter=4000,maxfev=4000))
        z=r.x[0]+1j*r.x[1]
        if r.fun<1e-18 and 1e-8<abs(z)<1e8 and abs(z.imag)>1e-9:
            if not any(abs(z-w)<1e-6*max(1,abs(z)) for w in found): found.append(z)
    return found   # upper half plane reps (|z|<=1 branch); z->1/z and conj give the rest

print("======== T POINTS vs COUPLING  (square lattice cylinder) ========")
print(" a       regime   L=4        L=6")
for a in [5.0,3.0,1.5,1.05,0.95,0.60,0.4142,0.30,0.15,0.05]:
    row=[]
    for L in [4,6]:
        row.append(len(find_all_T(L,a,'square')))
    reg='FM ' if a>1 else 'AF '
    print(f" {a:6.4f}  {reg}      {row[0]:<10d} {row[1]:<10d}")

print("\n======== TRIANGULAR (frustrated when AF) ========")
print(" a       regime   L=4        L=6")
for a in [3.0,1.5,0.60,0.30,0.15]:
    row=[len(find_all_T(L,a,'tri')) for L in [4,6]]
    print(f" {a:6.4f}  {'FM ' if a>1 else 'AF '}      {row[0]:<10d} {row[1]:<10d}")
