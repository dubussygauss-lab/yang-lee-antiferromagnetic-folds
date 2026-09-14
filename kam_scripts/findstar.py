import numpy as np, time
exec(open('branch2.py').read().split('print("=== sanity')[0])

def nT(L,a,nx=150,ny=80): return len(scanmin(L,a,nx=nx,ny=ny))

print("=== bisect a*(L) = coupling at which the FIRST T point appears ===")
res={}
for L,(lo,hi) in [(4,(0.65,0.70)),(6,(0.70,0.75))]:
    t0=time.time()
    for _ in range(7):
        mid=0.5*(lo+hi)
        if nT(L,mid)>0: lo=mid
        else: hi=mid
    res[L]=0.5*(lo+hi)
    print(f"  L={L}:  a* in [{lo:.5f},{hi:.5f}]  -> {res[L]:.5f}   [{time.time()-t0:.0f}s]")

print("\n=== L=8: coarse bracket then bisect ===")
t0=time.time(); L=8
grid=[0.90,0.85,0.80,0.75,0.70]
prev=None; lo=hi=None
for a in grid:
    n=nT(L,a,nx=110,ny=60)
    print(f"    a={a:.2f}: {n} T pt(s)   [{time.time()-t0:.0f}s]")
    if n>0: lo=a; hi=prev if prev else a+0.05; break
    prev=a
if lo:
    for _ in range(5):
        mid=0.5*(lo+hi)
        if nT(L,mid,nx=110,ny=60)>0: lo=mid
        else: hi=mid
    res[8]=0.5*(lo+hi); print(f"  L=8:  a* -> {res[8]:.5f}   [{time.time()-t0:.0f}s]")

print(f"\n  a_c(2D AF square) = sqrt(2)-1 = {np.sqrt(2)-1:.5f}")
print("  a*(L):", {L:round(v,5) for L,v in sorted(res.items())})
