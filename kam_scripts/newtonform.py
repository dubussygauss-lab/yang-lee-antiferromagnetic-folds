import numpy as np
from fractions import Fraction
from dp import cm_Nm2
def hull(c):
    pts=[(m,int(c[m])) for m in range(len(c))]
    h=[]
    for p in pts:
        while len(h)>=2 and (h[-1][1]-h[-2][1])*(p[0]-h[-1][0])>=(p[1]-h[-1][1])*(h[-1][0]-h[-2][0]): h.pop()
        h.append(p)
    return h
def maxind_cyl(rows,N):
    """max independent set in a rows x N grid, periodic in N (0 if rows<=0)"""
    if rows<=0: return 0
    if N%2==0: return rows*N//2
    # odd cycle length: per row at most (N-1)/2 in the cyclic direction; do a quick DP
    import itertools
    cols=[s for s in range(1<<rows) if (s&(s<<1))==0]
    best={}
    tot=-1
    for s0 in cols:
        dp={s0:bin(s0).count('1')}
        for _ in range(N-1):
            nd={}
            for s,v in dp.items():
                for t in cols:
                    if s&t: continue
                    w=v+bin(t).count('1')
                    if nd.get(t,-1)<w: nd[t]=w
            dp=nd
        for s,v in dp.items():
            if not (s&s0): tot=max(tot,v)
    return tot
print("=== Newton polygon: predicted  slope 4 up to m = maxind(interior),  then slope 3 ===")
print("   L  N   Nb   maxind(int)   hull vertices (m,c)                 slopes")
for L in [3,4,5,6]:
    for N in [4,5,6,7]:
        if L*N>22: continue
        c,Nn=cm_Nm2(L,N); h=hull(c); Nb=(L-1)*N+L*N
        sl=[-(h[k+1][1]-h[k][1])/(h[k+1][0]-h[k][0]) for k in range(len(h)-1)]
        mi=maxind_cyl(L-2,N)
        half=[(m,cc) for m,cc in h if m<=L*N//2]
        print(f"   {L}  {N}  {Nb:3d}     {mi:3d}      {half}      {[round(x,3) for x in sl[:len(half)]]}",flush=True)
