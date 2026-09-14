import numpy as np, itertools, sympy as sp
u=sp.Symbol('u')
from dp import cm_Nm2
def sites(L,N): return [(i,j) for i in range(N) for j in range(L)]
def nbrs(L,N,s):
    i,j=s; out=[((i+1)%N,j),((i-1)%N,j)]
    if j+1<L: out.append((i,j+1))
    if j-1>=0: out.append((i,j-1))
    return out
def check(L,N):
    V=sites(L,N); idx={v:k for k,v in enumerate(V)}; Ns=L*N; Nb=(L-1)*N+L*N
    interior=[v for v in V if 0<v[1]<L-1]; boundary=[v for v in V if v[1] in (0,L-1)]
    # brute force alpha and the slope-3 characterisation (small sizes only)
    best=0; maxI=[]
    for r in range(len(interior)+1):
        found=False
        for I in itertools.combinations(interior,r):
            Is=set(I)
            if all(n not in Is for v in I for n in nbrs(L,N,v)):
                found=True; break
        if found: best=r
    alpha=best
    # count slope-3 configurations: S = I (maximum independent in interior) + B independent, S independent
    cnt={}
    for I in itertools.combinations(interior,alpha):
        Is=set(I)
        if any(n in Is for v in I for n in nbrs(L,N,v)): continue
        free=[b for b in boundary if all(n not in Is for n in nbrs(L,N,b))]
        for r in range(len(free)+1):
            for B in itertools.combinations(free,r):
                Bs=set(B)
                if any(n in Bs for v in B for n in nbrs(L,N,v)): continue
                m=alpha+r; cnt[m]=cnt.get(m,0)+1
    c,Nn=cm_Nm2(L,N)
    ok=all(int(c[m])==Nb-3*m-alpha and int(Nn[m])==cnt.get(m,0) for m in sorted(cnt) if m<=Ns//2)
    return alpha,Nb,cnt,[(m,int(c[m]),Nb-3*m-alpha,int(Nn[m]),cnt.get(m,0)) for m in sorted(cnt) if m<=Ns//2],ok
print("=== 6.3 check:  c_m = N_b - 3m - alpha  on the slope-3 edge,")
print("    with S = (maximum independent set of the interior) + (independent boundary set) ===\n")
print("  L N  alpha    m : c_m(DP)  predicted   N(m)(DP)  predicted")
for L,N in [(3,4),(3,6),(4,4),(4,6),(5,4)]:
    alpha,Nb,cnt,rows,ok=check(L,N)
    print(f"  {L} {N}   {alpha}")
    for m,cd,cp,nd,npd in rows:
        print(f"          {m:3d} : {cd:6d}  {cp:6d}     {nd:7d}  {npd:7d}   {'OK' if cd==cp and nd==npd else '***'}")
