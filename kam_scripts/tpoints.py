import numpy as np
from tm2d import transfer
from scipy.optimize import minimize

def mods(L,a,z,lat='square'):
    ev=np.linalg.eigvals(transfer(L,a,z,lat)); m=np.sort(np.abs(ev))[::-1]; return m

def g12(L,a,z,lat='square'):
    m=mods(L,a,z,lat); return np.log(m[0])-np.log(m[1])
def g13(L,a,z,lat='square'):
    m=mods(L,a,z,lat); return np.log(m[0])-np.log(m[2])

def find_T(L,a,seed,lat='square'):
    """minimise (log|l1/l2|)^2+(log|l1/l3|)^2 over complex z"""
    f=lambda v: g12(L,a,v[0]+1j*v[1],lat)**2+g13(L,a,v[0]+1j*v[1],lat)**2
    r=minimize(f,[seed.real,seed.imag],method='Nelder-Mead',
               options=dict(xatol=1e-12,fatol=1e-24,maxiter=20000,maxfev=20000))
    return r.x[0]+1j*r.x[1], r.fun

print("=== finite-size note: at real a the AF gap at z=1 closes EXPONENTIALLY in L")
print("    (true H_c transition only at L->inf) ===")
for a in [0.2,0.1]:
    gs=[g12(L,a,1.0) for L in [2,3,4,5,6]]
    print(f"  a={a}: gap at z=1 for L=2..6 : "+", ".join(f"{g:.2e}" for g in gs))

print("\n=== T points (|l1|=|l2|=|l3|) for the SQUARE-lattice strip ===")
L=4
for a,tag in [(3.0,'FM'),(0.30,'AF'),(0.15,'AF')]:
    found=[]
    for seed in [0.3+0.6j,-0.5+0.8j,0.8+0.5j,-1.5+1.0j,0.2+1.4j,1.5+0.8j,-0.3+0.3j,0.6+0.2j]:
        zT,res=find_T(L,a,seed)
        if res<1e-18 and abs(zT)>1e-6:
            if not any(abs(zT-w)<1e-5 for w in found): found.append(zT)
    found=sorted(found,key=lambda w:(round(abs(w),6),np.angle(w)))
    print(f"  a={a:5.2f} ({tag}): {len(found)} T point(s)")
    for w in found:
        print(f"      z={w:.6f}   |z|={abs(w):.6f}  arg/pi={np.angle(w)/np.pi:.6f}   res={g12(L,a,w)**2+g13(L,a,w)**2:.1e}")
