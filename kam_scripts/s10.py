import numpy as np, time
exec(open('s9.py').read().split('print("=== re-check')[0])
print("=== push a upward: does a*(L) -> 1 ? ===",flush=True)
for L,alist in [(4,[0.72,0.76]),(6,[0.85,0.92,0.97]),(8,[0.90,0.95,0.98]),(10,[0.95,0.98])]:
    for a in alist:
        t0=time.time(); h=scanmin2(L,a,nx=110,ny=70)
        im = f"Im={sorted(h,key=lambda w:-abs(w))[0].imag:.2e}" if h else ""
        print(f"   L={L:2d} a={a:.2f}: {len(h)} T pt(s)  {im}   [{time.time()-t0:.0f}s]",flush=True)
print("\n=== control: FERROMAGNETIC side, a>1 ===",flush=True)
for L in [4,6,8]:
    for a in [1.02,1.2,3.0]:
        h=scanmin2(L,a,nx=110,ny=70)
        print(f"   L={L} a={a:.2f}: {len(h)} T pt(s)",flush=True)
