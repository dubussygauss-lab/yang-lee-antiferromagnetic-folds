import numpy as np, mpmath as mp
from compete import mk, polmatpow
mp.mp.dps=200
def frac(L,s,N):
    M,n=mk(L,s); c=np.trim_zeros(polmatpow(M,N),'f')
    if len(c)<2: return None,0
    co=[mp.mpf(float(x)) if abs(x)<1e300 else None for x in c]
    r=mp.polyroots([mp.mpf(repr(float(x))) for x in c],maxsteps=3000,extraprec=4000)
    bad=sum(1 for x in r if not(abs(mp.im(x))<mp.mpf(10)**(-40)*max(abs(x),1) and mp.re(x)<0))
    return bad/len(r),len(r)
print("=== redo with 200-digit root finding (degree-60 float roots were garbage) ===")
print("   L  slope    N=12        N=16        N=20")
for L in [2,3,4,5]:
    for s in [3,4]:
        out=[]
        for N in [12,16,20]:
            try:
                f,d=frac(L,s,N); out.append(f"{f:.4f}({d})" if f is not None else "degen")
            except Exception as e: out.append(type(e).__name__)
        print(f"   {L}   {s}    "+"   ".join(f"{x:>11s}" for x in out),flush=True)
