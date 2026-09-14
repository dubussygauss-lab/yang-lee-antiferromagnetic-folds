import numpy as np, itertools, sympy as sp
from fractions import Fraction
u=sp.Symbol('u'); lam=sp.Symbol('lambda')
INF=1e18
def pieces(L):
    C=np.array(list(itertools.product([1,-1],repeat=L)))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=(C==1).sum(1)
    inter=np.array([[int((C[i]==C[j]).sum()) for j in range(len(C))] for i in range(len(C))])
    return C,intra,up,inter
def karp_minmean(E):
    """Karp: one O(S^3) pass."""
    S=len(E); D=np.full((S+1,S),INF); D[0,0]=0.0
    for k in range(1,S+1):
        D[k]=np.min(D[k-1][:,None]+E,axis=0)
    best=INF
    for v in range(S):
        if D[S,v]>=INF: continue
        m=-INF
        for k in range(S):
            if D[k,v]<INF: m=max(m,(D[S,v]-D[k,v])/(S-k))
        best=min(best,m)
    return best
def build(L,slope,verbose=False):
    C,intra,up,inter=pieces(L); S=len(C)
    E=(intra[None,:]+inter+slope*up[None,:]).astype(float)
    mm=Fraction(karp_minmean(E)).limit_denominator(64)
    p=mm.denominator
    if p>1:                                    # optimal cycle has period p -> use p-step matrix
        Ep=E.copy(); UP=up.astype(float).copy(); ARG=np.tile(np.arange(S),(S,1))
        upsum=np.tile(up.astype(float),(S,1))  # up-count accumulated on the step
        for _ in range(p-1):
            T=Ep[:,:,None]+E[None,:,:]
            k=np.argmin(T,axis=1); Ep=np.min(T,axis=1)
            upsum=np.take_along_axis(upsum,k,axis=1)*0 + upsum[np.arange(S)[:,None],k] + up[None,:]
        E,up_eff,step=Ep,upsum,p
    else:
        up_eff=np.tile(up.astype(float),(S,1)); step=1
    mmv=float(mm)*step
    W=E-mmv; h=np.zeros(S)
    for _ in range(3000): h=np.min(W+h[None,:],axis=1); h-=h.min()
    R=W+h[None,:]-h[:,None]; Z=np.abs(R)<1e-8
    keep=np.arange(S)
    while True:
        sub=Z[np.ix_(keep,keep)]; k2=keep[sub.any(1)&sub.any(0)]
        if len(k2)==len(keep): break
        keep=k2
    M=sp.zeros(len(keep),len(keep))
    for i,c in enumerate(keep):
        for j,d in enumerate(keep):
            if Z[c,d]: M[i,j]=u**int(round(up_eff[c,d]))
    return M,mm,step,R.min(),len(keep),S
print("  L  slope   min-mean  step  states  char poly of M(u)")
for L,s in [(2,3),(3,3),(3,4),(4,3),(4,4),(5,3),(5,4),(6,3),(6,4)]:
    try:
        M,mm,st,rmin,n,S=build(L,s)
        cp=sp.factor(sp.expand(M.charpoly(lam).as_expr())) if n>0 else 0
        print(f"  {L}   {s}     {mm}      {st}    {n}/{S}   {cp}",flush=True)
    except Exception as e:
        print(f"  {L}   {s}   failed {type(e).__name__}: {e}",flush=True)
