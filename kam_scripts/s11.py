import numpy as np, time
exec(open('s9.py').read().split('print("=== re-check')[0])
print("=== a*(L): push upward (small L only) ===",flush=True)
for L,alist in [(4,[0.72,0.78]),(6,[0.85,0.93])]:
    for a in alist:
        t0=time.time(); h=scanmin2(L,a,nx=100,ny=60)
        im=f"Im={sorted(h,key=lambda w:-abs(w))[0].imag:.2e}" if h else ""
        print(f"   L={L} a={a:.2f}: {len(h)} T pt {im}  [{time.time()-t0:.0f}s]",flush=True)
print("=== FM control ===",flush=True)
for L in [4,6]:
    for a in [1.02,1.3,3.0]:
        h=scanmin2(L,a,nx=100,ny=60)
        print(f"   L={L} a={a:.2f}: {len(h)} T pt",flush=True)
