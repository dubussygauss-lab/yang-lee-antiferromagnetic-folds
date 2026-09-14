import numpy as np, itertools, time
INF=10**9
def cols(L): return list(itertools.product([1,-1],repeat=L))
def intra(c,L): return sum(1 for j in range(L-1) if c[j]==c[j+1])          # aligned bonds inside a column
def inter(c,d,L): return sum(1 for j in range(L) if c[j]==d[j])           # aligned bonds between columns
def up(c): return sum(1 for x in c if x==1)

def cm_Nm(L,N):
    """tropical DP over columns of an L x N cylinder (free in L, periodic in N).
       returns c_m = min #aligned bonds with m up spins, and the degeneracy N(m)."""
    C=cols(L); S=len(C); Ns=L*N
    IA=[intra(c,L) for c in C]; U=[up(c) for c in C]
    IE=[[inter(C[i],C[j],L) for j in range(S)] for i in range(S)]
    best=[INF]*(Ns+1); cnt=[0]*(Ns+1)
    for s0 in range(S):                                   # fix first column (periodic closure)
        cost=np.full((S,Ns+1),INF,dtype=np.int64); mult=np.zeros((S,Ns+1),dtype=object)
        cost[s0,U[s0]]=IA[s0]; mult[s0,U[s0]]=1
        for step in range(1,N):
            nc=np.full((S,Ns+1),INF,dtype=np.int64); nm=np.zeros((S,Ns+1),dtype=object)
            for i in range(S):
                row=cost[i]
                idx=np.nonzero(row<INF)[0]
                if len(idx)==0: continue
                for j in range(S):
                    w=IE[i][j]+IA[j]; uj=U[j]
                    for m in idx:
                        v=row[m]+w; mm=m+uj
                        if v<nc[j,mm]: nc[j,mm]=v; nm[j,mm]=mult[i,m]
                        elif v==nc[j,mm]: nm[j,mm]+=mult[i,m]
            cost,mult=nc,nm
        for m in range(Ns+1):
            if cost[s0,m]>=INF: continue
            tot=cost[s0,m]+IE[s0][s0]*0   # closure bond added below
            # closure: bonds between last column (index s0's predecessor) already counted;
            # we must add the wrap bond between the LAST column and the first.
        # handled below by re-running with explicit wrap
    return None

# simpler & safe: track the last column too
def cm_Nm2(L,N):
    C=cols(L); S=len(C); Ns=L*N
    IA=[intra(c,L) for c in C]; U=[up(c) for c in C]
    IE=[[inter(C[i],C[j],L) for j in range(S)] for i in range(S)]
    best=[INF]*(Ns+1); cnt=[0]*(Ns+1)
    for s0 in range(S):
        cost=np.full((S,Ns+1),INF,dtype=np.int64); mult=[[0]*(Ns+1) for _ in range(S)]
        cost[s0,U[s0]]=IA[s0]; mult[s0][U[s0]]=1
        for step in range(1,N):
            nc=np.full((S,Ns+1),INF,dtype=np.int64); nm=[[0]*(Ns+1) for _ in range(S)]
            for i in range(S):
                idx=np.nonzero(cost[i]<INF)[0]
                if len(idx)==0: continue
                for j in range(S):
                    w=IE[i][j]+IA[j]; uj=U[j]
                    for m in idx:
                        v=cost[i][m]+w; mm=m+uj
                        if v<nc[j,mm]: nc[j,mm]=v; nm[j][mm]=mult[i][m]
                        elif v==nc[j,mm]: nm[j][mm]+=mult[i][m]
            cost,mult=nc,nm
        for j in range(S):
            w=IE[j][s0]                       # wrap-around bonds
            for m in range(Ns+1):
                if cost[j][m]>=INF: continue
                v=cost[j][m]+w
                if v<best[m]: best[m]=v; cnt[m]=mult[j][m]
                elif v==best[m]: cnt[m]+=mult[j][m]
    return best,cnt

if __name__=='__main__':
    from zvar import Zpoly
    import sympy as sp
    a,z=sp.symbols('a z')
    print("=== verify DP against brute-force Ztilde ===")
    for (L,N) in [(2,3),(2,4),(3,4),(4,3)]:
        b,c=cm_Nm2(L,N)
        P,_,_=Zpoly(L,N); F=sp.expand(P.as_expr())
        ok=True
        for m in range(L*N+1):
            co=sp.Poly(F,a,z).as_dict()
            terms={i:v for (i,j),v in co.items() if j==m}
            if not terms: continue
            i0=min(terms); 
            if b[m]!=i0 or c[m]!=terms[i0]: ok=False; print("   mismatch at m=",m,b[m],i0,c[m],terms[i0])
        print(f"   L={L} N={N}: {'OK' if ok else 'FAIL'}   c_m={b}   N(m)={c}")
