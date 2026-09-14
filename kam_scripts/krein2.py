import numpy as np
from krein import Tc, Mreal
np.seterr(all='ignore')

def match(e1,e2):
    for ph in [1,1j,-1,-1j,np.exp(1j*np.pi/4),np.exp(3j*np.pi/4)]:
        A=np.sort_complex(e1); B=np.sort_complex(e2*ph)
        if np.max(np.abs(A-B))<1e-8*max(1,np.max(np.abs(A))): return ph
    return None
print("=== similarity check, phase searched properly ===")
for L in [2,3,4]:
    for a,x in [(0.5,3.7),(2.0,0.31),(0.3,0.02),(1.5,55.0)]:
        ph=match(np.linalg.eigvals(Tc(L,a,-x)),np.linalg.eigvals(Mreal(L,a,x)))
        print(f"  L={L} a={a} x={x}: global phase = {ph}")

print("\n=== EXCEPTIONAL POINTS on z=-x : real discriminant, exact sign changes ===")
def disc_real(L,a,x):
    ev=np.linalg.eigvals(Mreal(L,a,x)); n=len(ev); d=1.0
    for i in range(n):
        for j in range(i+1,n): d*= float(np.real((ev[i]-ev[j])**2))
    return d
def crossings(L,a,N=6000,lo=1e-4,hi=1e4):
    xs=np.geomspace(lo,hi,N); v=np.array([np.sign(disc_real(L,a,x)) for x in xs])
    return int(np.sum(np.diff(v)!=0))
for L in [2,3,4]:
    fm=[crossings(L,a) for a in [3.0,1.5,1.05]]
    af=[crossings(L,a) for a in [0.95,0.7,0.5,0.3]]
    print(f"  L={L}:  FM (a=3,1.5,1.05) -> {fm}      AF (a=0.95,0.7,0.5,0.3) -> {af}")
