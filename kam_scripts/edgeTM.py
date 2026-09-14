import numpy as np, itertools, sympy as sp
u=sp.Symbol('u'); lam=sp.Symbol('lambda')
def pieces(L):
    C=list(itertools.product([1,-1],repeat=L))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=np.array([sum(1 for x in c if x==1) for c in C])
    A=np.array(C)
    inter=np.array([[int(np.sum(A[i]==A[j])) for j in range(len(C))] for i in range(len(C))])
    return C,intra,up,inter
def minmean(E):
    S=len(E); P=E.copy(); best=np.inf
    for n in range(1,S+1):
        d=np.diag(P)
        if np.isfinite(d).any(): best=min(best,np.min(d)/n)
        P=np.min(P[:,:,None]+E[None,:,:],axis=1)
    return best
def edge_matrix(L,slope,iters=4000):
    C,intra,up,inter=pieces(L); S=len(C)
    E=(intra[None,:]+inter+slope*up[None,:]).astype(float)
    mm=minmean(E); W=E-mm
    h=np.zeros(S)
    for _ in range(iters):
        h=np.min(W+h[None,:],axis=1); h-=h.min()
    R=W+h[None,:]-h[:,None]          # R[c,d] = W[c,d] + h[d] - h[c]
    Z=np.abs(R)<1e-9
    keep=np.where(Z.any(axis=1)&Z.any(axis=0))[0]        # drop unreachable states
    # iterate the reachability trim
    while True:
        sub=Z[np.ix_(keep,keep)]
        k2=keep[sub.any(axis=1)&sub.any(axis=0)]
        if len(k2)==len(keep): break
        keep=k2
    M=sp.zeros(len(keep),len(keep))
    for i,c in enumerate(keep):
        for j,d in enumerate(keep):
            if Z[c,d]: M[i,j]=u**int(up[d])
    return M,mm,R.min(),len(keep),S
from dp import cm_Nm2
from fractions import Fraction
def edge_polys(L,N):
    c,Nn=cm_Nm2(L,N); pts=[(m,int(c[m])) for m in range(len(c))]
    h=[]
    for p in pts:
        while len(h)>=2 and (h[-1][1]-h[-2][1])*(p[0]-h[-1][0])>=(p[1]-h[-1][1])*(h[-1][0]-h[-2][0]): h.pop()
        h.append(p)
    out=[]
    for k in range(len(h)-1):
        (m1,c1),(m2,c2)=h[k],h[k+1]; sl=Fraction(c2-c1,m2-m1)
        co={}
        for m in range(m1,m2+1):
            if Fraction(int(c[m]))==c1+sl*(m-m1): co[m-m1]=int(Nn[m])
        out.append((-sl,m1,m2,co))
    return out
print("=== edge transfer matrices M(u) per Newton slope ===")
for L in [2,3,4]:
    print(f"\n--- L={L} ---")
    slopes=sorted({s for (s,_,_,_) in edge_polys(L,8 if L<4 else 6)})
    for s in slopes:
        if s<=0: continue
        M,mm,rmin,n,S=edge_matrix(L,int(s))
        print(f"  slope {int(s)}: min-mean={mm}, R>=0: {rmin>-1e-9}, states {n}/{S}")
        print(f"    charpoly: {sp.factor(sp.expand(M.charpoly(lam).as_expr()))}")
        # verify against DP for a few N
        for N in ([6,8,10] if L<4 else [4,6]):
            eps=[e for e in edge_polys(L,N) if e[0]==s]
            if not eps: continue
            tgt=sum(v*u**k for k,v in eps[0][3].items())
            got=sp.expand((M**N).trace())
            print(f"      N={N}: tr(M^N)={sp.Poly(got,u).all_coeffs()[::-1] if got!=0 else 0}"
                  f"  target={[eps[0][3].get(k,0) for k in range(eps[0][2]-eps[0][1]+1)]}"
                  f"  match={sp.simplify(got-tgt)==0}")
