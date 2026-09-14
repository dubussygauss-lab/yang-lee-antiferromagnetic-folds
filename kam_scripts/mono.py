import numpy as np
from second import build
np.seterr(all='ignore')
print("=== is F(k)=2Re[N conj(h_k)] monotone in k for generic z? ===")
rng=np.random.default_rng(0); bad=0; tot=0
for L in [4,6]:
    for _ in range(14):
        z=rng.uniform(-2,2)+1j*rng.uniform(-2,2)
        if abs(z)<0.05 or abs(z-1)<0.05: continue
        try: c,lam0,N,H2=build(L,z)
        except Exception: continue
        w_=np.exp(2j*np.pi/L)
        h=np.array([sum(H2[0,m]*w_**(k*m) for m in range(L)) for k in range(L)])
        F=np.array([2*np.real(N*np.conj(hk)) for hk in h])
        half=F[:L//2+1]; mono=np.all(np.diff(half)<0) or np.all(np.diff(half)>0)
        tot+=1; bad+= (not mono)
        if not mono: print(f"   NON-monotone: L={L} z={z:.3f}  F={np.round(F,4)}")
print(f"   monotone on k=0..L/2 in {tot-bad}/{tot} random z")
print("\n=== argmax/argmin of F over random z (decides which k tops the tower) ===")
for L in [4,6]:
    a0=a1=0
    for _ in range(20):
        z=rng.uniform(-2,2)+1j*rng.uniform(-2,2)
        if abs(z)<0.05 or abs(z-1)<0.05: continue
        c,lam0,N,H2=build(L,z); w_=np.exp(2j*np.pi/L)
        h=np.array([sum(H2[0,m]*w_**(k*m) for m in range(L)) for k in range(L)])
        F=np.array([2*np.real(N*np.conj(hk)) for hk in h])
        a0+= (np.argmax(F)==0); a1+= (np.argmin(F)==L//2)
    print(f"   L={L}: argmax F = k=0 in {a0} cases ; argmin F = k=L/2 in {a1} cases (of ~20)")
