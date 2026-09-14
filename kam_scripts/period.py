import numpy as np, itertools
from step4 import Tmod, sqrtm1, v2
p=65537
def s_seq(L,Nmax):
    """s_N = tr(T^N)/2^(LN/2)  mod p  (sqrt2 exists since p = 1 mod 8)"""
    I=sqrtm1(p)
    r2=None
    for x in range(2,p):
        if (x*x)%p==2: r2=x; break
    inv=pow(pow(r2,L,p),p-2,p)          # (2^{L/2})^{-1} mod p
    T=Tmod(L,p,I); A=np.eye(len(T),dtype=np.int64); out=[]
    f=1
    for n in range(1,Nmax+1):
        A=(A@T)%p; f=(f*inv)%p
        out.append(int((np.trace(A)%p)*f%p))
    return out
print("   L  v2(L)  period m(L)   m/2^(v2(L)+3)   zeros in one period")
for L in range(2,10):
    s=s_seq(L,400)
    m=None
    for cand in range(1,200):
        if all(s[i]==s[i+cand] for i in range(0,400-cand-1)): m=cand; break
    zs=[n for n in range(1,(m or 0)+1) if s[n-1]==0]
    need=2**(v2(L)+3)
    print(f"   {L:2d}    {v2(L)}       {m:4d}        {m/need if m else '-':>8}      {zs if zs else '(none)'}",flush=True)
