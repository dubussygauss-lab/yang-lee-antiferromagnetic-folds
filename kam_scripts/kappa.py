import numpy as np, time
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, LinearOperator
import mpmath as mp
def hs_states(w):
    """independent sets on a path of w vertices, as bitmasks"""
    return [s for s in range(1<<w) if (s & (s<<1))==0]
def hs_Lambda(w, dps=40):
    S=hs_states(w); n=len(S); idx={s:i for i,s in enumerate(S)}
    rows=[];cols=[]
    for i,s in enumerate(S):
        comp=((1<<w)-1) & ~s
        # enumerate subsets of comp that are independent
        t=comp
        while True:
            if (t & (t<<1))==0: rows.append(i); cols.append(idx[t])
            if t==0: break
            t=(t-1)&comp
    A=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(n,n)).tocsr()
    v=np.ones(n)/np.sqrt(n)
    for _ in range(4000):
        w2=A@v; nrm=np.linalg.norm(w2); v=w2/nrm
    lam=float(v@(A@v))
    return n,lam
print("=== INDEPENDENT computation: hard squares on a strip of width w ===")
print("   (built directly from independent sets, NOT from the Ising reduction)\n")
print("   w  states   Lambda_w              Lambda_w/Lambda_{w-1}")
lams={}
for w in range(1,19):
    t0=time.time(); n,lam=hs_Lambda(w); lams[w]=lam
    r=f"{lam/lams[w-1]:.12f}" if w>1 else ""
    print(f"  {w:3d} {n:7d}  {lam:.14f}   {r}   [{time.time()-t0:.0f}s]",flush=True)
print("\n=== cross-check against MY Ising-derived Lambda (L = w+2) ===")
mine={3:1.618034,4:2.414214,5:3.631381,6:5.457705,7:8.203259,8:12.329882,
      9:18.532407,10:27.855099,11:41.867553,12:62.928946,13:94.585231}
for L,v in mine.items():
    w=L-2
    if w in lams: print(f"   L={L:2d} (w={w:2d}): Ising-derived {v:.6f}  vs hard-square {lams[w]:.6f}   "
                        f"{'MATCH' if abs(v-lams[w])<2e-6*max(1,v) else 'DIFFER'}")
print("\n=== extrapolate kappa = lim Lambda_w / Lambda_{w-1} ===")
r=[lams[w]/lams[w-1] for w in range(2,19)]
print("   raw ratios (last 6):", [f"{x:.12f}" for x in r[-6:]])
# Richardson / Aitken on the ratio sequence
a=np.array(r)
for _ in range(3):
    a=a[2:]-(a[2:]-a[1:-1])**2/(a[2:]-2*a[1:-1]+a[:-2]+1e-300)
print("   Aitken-accelerated:", [f"{x:.14f}" for x in a[-4:]])
