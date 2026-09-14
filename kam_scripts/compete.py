import numpy as np, time
from big import build_M
from edgeTM2 import build as build2
import sympy as sp
u=sp.Symbol('u')
# CORRECTION to my framing: Newton edges do NOT compete.  Each edge of horizontal
# length (m2-m1) carries exactly that many zeros, scaling as z ~ u a^s with its own s.
# The zeros are PARTITIONED by edge.  So the question is not "which dominates" but
# "what fraction of EACH edge's zeros leaves the negative real axis", weighted by length.
def polmatpow(M,N):
    """M: n x n array of 1-D coefficient arrays (poly in u). returns tr(M^N) coeffs."""
    n=len(M)
    def mul(A,B):
        C=[[np.zeros(1) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for k in range(n):
                if A[i][k].size==1 and A[i][k][0]==0: continue
                for j in range(n):
                    if B[k][j].size==1 and B[k][j][0]==0: continue
                    C[i][j]=np.polyadd(C[i][j],np.convolve(A[i][k],B[k][j]))
        return C
    R=[[np.array([1.0]) if i==j else np.zeros(1) for j in range(n)] for i in range(n)]
    P=[row[:] for row in M]; e=N
    while e:
        if e&1: R=mul(R,P)
        P=mul(P,P); e>>=1
    t=np.zeros(1)
    for i in range(n): t=np.polyadd(t,R[i][i])
    return t
def frac_nonreal(Mpoly,N):
    c=polmatpow(Mpoly,N)
    c=np.trim_zeros(c,'f')
    if len(c)<2: return None,0
    r=np.roots(c)
    bad=np.sum(~((np.abs(r.imag)<1e-8*np.maximum(np.abs(r),1))&(r.real<0)))
    return bad/len(r), len(r)
def mk(L,slope):
    if slope==4:
        n,ent,upk,mm=build_M(L,4,verbose=False)
        M=[[np.zeros(1) for _ in range(n)] for _ in range(n)]
        for i,j,e in ent:
            v=np.zeros(e+1); v[0]=1.0
            M[i][j]=np.polyadd(M[i][j],v)
        return M,n
    Ms,mm,st,rmin,n,S=build2(L,3)
    A=[[np.zeros(1) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            p=sp.Poly(Ms[i,j],u) if Ms[i,j]!=0 else None
            if p is None: continue
            A[i][j]=np.array([float(x) for x in p.all_coeffs()])
    return A,n
print("=== fraction of each edge's zeros that LEAVE the negative real axis ===")
print("   (computed from tr(M(u)^N) at large N; edges partition the zeros)\n")
print("   L  slope  states   N     #zeros   fraction off-axis")
for L in [2,3,4,5,6,7]:
    for s in [3,4]:
        try:
            M,n=mk(L,s)
        except Exception as e:
            print(f"   {L}   {s}    -- {type(e).__name__}"); continue
        for N in [60]:
            f,d=frac_nonreal(M,N)
            if f is None: print(f"   {L}   {s}   {n:4d}   {N:3d}     -        (degenerate)"); continue
            print(f"   {L}   {s}   {n:4d}   {N:3d}    {d:5d}     {f:.4f}",flush=True)
