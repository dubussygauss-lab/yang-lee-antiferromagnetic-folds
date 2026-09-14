import numpy as np, time
from fractions import Fraction
def popcount(x):
    x=x.astype(np.uint32)
    x=x-((x>>1)&0x55555555); x=(x&0x33333333)+((x>>2)&0x33333333)
    x=(x+(x>>4))&0x0F0F0F0F
    return ((x*0x01010101)>>24).astype(np.int16)
def tables(L):
    idx=np.arange(1<<L,dtype=np.uint32)
    up=popcount(idx)                                  # #up spins  (bit=1 -> up)
    mask=(1<<(L-1))-1
    intra=(L-1)-popcount(((idx^(idx>>1))&mask))       # #aligned bonds inside a column
    return idx,up,intra
def build_M(L,slope,chunk=2048,verbose=True):
    S=1<<L; idx,up,intra=tables(L)
    mm = (3*L)//2 if slope==3 else 2*L-1
    assert (slope==4) or (3*L)%2==0, "half-integral min-mean: use the period-2 version"
    base=(intra+slope*up).astype(np.int16)            # depends only on d
    # h(c) = min_d [ E(c,d) - mm + h(d) ],  E(c,d) = base[d] + (L - popcount(c^d))
    h=np.zeros(S,dtype=np.float64)
    t0=time.time()
    for it in range(600):
        new=np.empty(S)
        for a0 in range(0,S,chunk):
            a1=min(a0+chunk,S)
            xr=idx[a0:a1,None]^idx[None,:]
            row=(base[None,:]+(L-popcount(xr))).astype(np.float64)-mm+h[None,:]
            new[a0:a1]=row.min(axis=1)
        new-=new.min()
        if np.max(np.abs(new-h))<1e-12: h=new; break
        h=new
    if verbose: print(f"    potential converged in {it+1} iters [{time.time()-t0:.0f}s]")
    # zero-reduced-cost edges
    rows=[]; cols=[]
    for a0 in range(0,S,chunk):
        a1=min(a0+chunk,S)
        xr=idx[a0:a1,None]^idx[None,:]
        R=(base[None,:]+(L-popcount(xr))).astype(np.float64)-mm+h[None,:]-h[a0:a1,None]
        r,c=np.nonzero(np.abs(R)<1e-9)
        rows.append(r+a0); cols.append(c)
    rows=np.concatenate(rows); cols=np.concatenate(cols)
    keep=np.unique(np.concatenate([rows,cols]))
    while True:
        m=np.isin(rows,keep)&np.isin(cols,keep)
        k2=np.unique(np.concatenate([rows[m],cols[m]]))
        # also require in- and out-degree
        k2=np.intersect1d(np.unique(rows[m]),np.unique(cols[m]))
        if len(k2)==len(keep): break
        keep=k2
    m=np.isin(rows,keep)&np.isin(cols,keep)
    pos={v:i for i,v in enumerate(keep)}
    n=len(keep)
    ent=[(pos[r],pos[c],int(up[c])) for r,c in zip(rows[m],cols[m])]
    return n,ent,up[keep],mm
def gap(n,ent,z):
    M=np.zeros((n,n),dtype=complex)
    for i,j,e in ent: M[i,j]+=z**e
    ev=np.sort(np.abs(np.linalg.eigvals(M)))[::-1]
    return np.log(ev[0]/ev[1]) if ev[1]>0 else np.inf
print("=== push L as far as CPU allows (slope 4) ===")
print("  L   states   min-mean   |u| where gap=0 on arg u = 3pi/4     time")
for L in range(3,14):
    t0=time.time()
    try:
        n,ent,upk,mm=build_M(L,4,verbose=False)
        # bisect the equimodular crossing on the ray arg u = 3pi/4
        ray=lambda r: gap(n,ent,r*np.exp(0.75j*np.pi))
        rs=np.geomspace(0.05,60,400); g=np.array([ray(r) for r in rs])
        cr=[0.5*(rs[i]+rs[i+1]) for i in range(len(rs)-1) if g[i]*g[i+1]<0 or abs(g[i])<1e-9]
        print(f"  {L:2d}   {n:5d}     {mm:4d}      {[round(x,5) for x in cr[:4]] if cr else 'none'}"
              f"        [{time.time()-t0:.0f}s]",flush=True)
    except MemoryError:
        print(f"  {L:2d}   MEMORY LIMIT reached",flush=True); break
