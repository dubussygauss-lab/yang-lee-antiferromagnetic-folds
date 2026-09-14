import numpy as np, time
exec(open('branch2.py').read().split('print("=== sanity')[0])
def nT(L,a,nx=100,ny=55): return len(scanmin(L,a,nx=nx,ny=ny))
L=8; t0=time.time()
lo,hi=None,None
for a in [0.85,0.80,0.78,0.76,0.74]:
    n=nT(L,a); print(f"   a={a:.2f}: {n} T pt(s)  [{time.time()-t0:.0f}s]",flush=True)
    if n>0: lo=a; break
    hi=a
if lo is not None and hi is not None:
    for _ in range(4):
        mid=0.5*(lo+hi)
        if nT(L,mid)>0: lo=mid
        else: hi=mid
        print(f"     [{lo:.5f},{hi:.5f}]  [{time.time()-t0:.0f}s]",flush=True)
    print(f"  L=8: a* -> {0.5*(lo+hi):.5f}")
