import numpy as np, time
from scipy.optimize import minimize
from fast2 import prep, top3
np.seterr(all='ignore')

# --- analytic input ---
# T = D M D with M[s,s'] = exp(u s.s'), u=(1/2)ln a.  At a=1 (u=0) M is the all-ones
# matrix => T is RANK ONE:  lam0 = (z^{1/2}+z^{-1/2})^L , and 2^L-1 zeros.
# So near a=1 the spectrum is  lam0 = O(1)  plus a whole tower of O(t), t=tanh u.
# Three eigenvalues can only become equimodular where lam0 itself is SMALL,
# i.e. near z = -1, where (z^{1/2}+z^{-1/2})^L -> 0.
def lam0(L,z): return ((np.sqrt(complex(z))+1/np.sqrt(complex(z))))**L

print("=== check the rank-1 statement at a=1 ===")
for L in [4,6]:
    for z in [-0.3+0.2j, 2.0]:
        m=np.sort(np.abs(np.linalg.eigvals(__import__('blocks').Tfull(L,1.0,z))))[::-1]
        print(f"  L={L} z={z}:  |lam1|={m[0]:.8g}  predicted |lam0|={abs(lam0(L,z)):.8g}"
              f"   |lam2|/|lam1|={m[1]/m[0]:.2e}")

def R(L,a,z):
    m=top3(L,a,z)
    if m[1]<=0 or m[2]<=0: return 1e9
    return np.log(m[0]/m[1])**2+np.log(m[0]/m[2])**2

def scan_near_minus1(L,a,rmax=0.9,nr=60,nt=60):
    """polar grid in eta = z+1 (the corner z=-1 that the earlier scans EXCLUDED)"""
    rr=np.geomspace(1e-5,rmax,nr); tt=np.linspace(0,2*np.pi,nt,endpoint=False)
    best=[]; G=np.empty((nt,nr))
    for i,th in enumerate(tt):
        for j,r in enumerate(rr): G[i,j]=R(L,a,-1+r*np.exp(1j*th))
    hits=[]
    for i in range(nt):
        for j in range(1,nr-1):
            nb=[G[(i-1)%nt,j],G[(i+1)%nt,j],G[i,j-1],G[i,j+1]]
            if G[i,j]<=min(nb):
                z0=-1+rr[j]*np.exp(1j*tt[i])
                r=minimize(lambda v:R(L,a,v[0]+1j*v[1]),[z0.real,z0.imag],
                           method='Nelder-Mead',options=dict(xatol=1e-14,fatol=1e-28,maxfev=800))
                z=r.x[0]+1j*r.x[1]
                if r.fun<1e-18 and abs(z.imag)>1e-13:
                    if not any(abs(z-w)<1e-7 for w in hits): hits.append(z)
    return hits

print("\n=== decisive test: is there a T point near z=-1 for a JUST below 1? ===")
print("    (the earlier grids excluded this corner: local-min test needs interior points)")
for L in [4,6]:
    for a in [0.99,0.95,0.90,0.80]:
        t0=time.time(); h=scan_near_minus1(L,a)
        h=sorted(h,key=lambda w:abs(w+1))
        s=", ".join(f"{w:.5f} (|z+1|={abs(w+1):.3f})" for w in h[:2])
        print(f"   L={L} a={a:.2f}: {len(h)} T pt(s)  {s}   [{time.time()-t0:.0f}s]",flush=True)
