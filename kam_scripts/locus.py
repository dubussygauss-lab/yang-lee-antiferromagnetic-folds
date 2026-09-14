import numpy as np
from big import build_M, gap
print("=== state count = Fibonacci F_L  (2,3,5,8,13,21,34,55,89,144,233 for L=3..13) ===\n")
print("=== equimodular locus of M(u): where do the N->oo zeros sit? ===")
print("  L  states   neg-real-axis interval where gap=0      off-axis component?")
for L in range(3,12):
    n,ent,upk,mm=build_M(L,4,verbose=False)
    xs=-np.geomspace(1e-3,1e3,600)
    g=np.array([gap(n,ent,x) for x in xs])
    onax=xs[np.abs(g)<1e-9]
    iv=f"[{onax.max():.4g}, {onax.min():.4g}]" if len(onax) else "none"
    # 2D scan for off-axis zeros of the gap (upper half plane, excluding arg=pi)
    rr=np.geomspace(0.02,200,150); th=np.linspace(0.02,np.pi-0.02,120)
    G=np.empty((len(th),len(rr)))
    for i,t in enumerate(th):
        for j,r in enumerate(rr): G[i,j]=gap(n,ent,r*np.exp(1j*t))
    s=np.sign(G-1e-12)
    off=bool(np.any(np.diff(s,axis=0)==-2)|np.any(np.diff(s,axis=1)!=0)) or (G.min()<1e-9)
    ang=""
    if G.min()<1e-9:
        i,j=np.unravel_index(np.argmin(G),G.shape)
        ang=f"  (min gap {G.min():.2e} at |u|={rr[j]:.4g}, arg/pi={th[i]/np.pi:.3f})"
    print(f"  {L:2d}  {n:5d}   {iv:28s}  {off}{ang}",flush=True)
