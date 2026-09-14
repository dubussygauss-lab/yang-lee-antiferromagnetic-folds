import numpy as np, mpmath as mp
from compete import mk, polmatpow
mp.mp.dps=160
def frac(L,s,N):
    M,n=mk(L,s); c=np.trim_zeros(polmatpow(M,N),'f')
    if len(c)<2: return None,0
    r=mp.polyroots([mp.mpf(repr(float(x))) for x in c],maxsteps=2000,extraprec=3000)
    bad=sum(1 for x in r if not(abs(mp.im(x))<mp.mpf(10)**(-30)*max(abs(x),1) and mp.re(x)<0))
    return bad/len(r),len(r)
print("   L  slope     N=8          N=12")
for L,s in [(3,3),(3,4),(4,3),(4,4),(5,4)]:
    out=[]
    for N in [8,12]:
        try:
            f,d=frac(L,s,N); out.append(f"{f:.4f}({d})" if f is not None else "degen")
        except Exception as e: out.append(type(e).__name__[:9])
    print(f"   {L}   {s}    "+"  ".join(f"{x:>12s}" for x in out),flush=True)
