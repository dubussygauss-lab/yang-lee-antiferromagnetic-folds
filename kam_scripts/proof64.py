import itertools, numpy as np
def nbrs(w,N,v):
    i,j=v; out=[((i+1)%N,j),((i-1)%N,j)]
    if j+1<w: out.append((i,j+1))
    if j-1>=0: out.append((i,j-1))
    return out
def max_ind_sets(w,N):
    V=[(i,j) for i in range(N) for j in range(w)]
    best=0; sets=[]
    for r in range(len(V),0,-1):
        found=[]
        for S in itertools.combinations(V,r):
            Ss=set(S)
            if all(n not in Ss for v in S for n in nbrs(w,N,v)): found.append(Ss)
        if found: return r,found
    return 0,[set()]
print("=== 6.3 constructive: are the maximum independent sets of the interior")
print("    exactly the two checkerboard classes? ===")
for w,N in [(1,4),(2,4),(3,4),(1,6),(2,6)]:
    r,S=max_ind_sets(w,N)
    chk=[{(i,j) for i in range(N) for j in range(w) if (i+j)%2==p} for p in (0,1)]
    print(f"  w={w} N={N}: alpha={r} (=wN/2? {r==w*N//2}), #maximum sets={len(S)},"
          f" both checkerboards attain: {all(c in S for c in chk)}")
print("\n=== free boundary sites given a checkerboard interior class ===")
def count_free(L,N):
    w=L-2
    inter=[(i,j) for i in range(N) for j in range(1,L-1)]
    bnd=[(i,j) for i in range(N) for j in (0,L-1)]
    I={(i,j) for (i,j) in inter if (i+j)%2==0}
    free=[b for b in bnd if all(n not in I for n in [( (b[0]+1)%N,b[1]),((b[0]-1)%N,b[1])]+
          ([(b[0],b[1]+1)] if b[1]+1<L else [])+([(b[0],b[1]-1)] if b[1]-1>=0 else []))]
    # pairwise non-adjacent?
    ok=all(not (abs((p[0]-q[0])%N) in (1,N-1) and p[1]==q[1]) and not (p[0]==q[0] and abs(p[1]-q[1])==1)
           for p,q in itertools.combinations(free,2))
    return len(free),ok
print("   L  N   #free boundary sites (predicted N)   pairwise non-adjacent?")
for L in [3,4,5,6]:
    for N in [4,6,8]:
        f,ok=count_free(L,N)
        print(f"   {L}  {N}      {f:3d}  (N={N})  {'OK' if f==N else '***'}        {ok}")
print("\n=== consequence: edge polynomial = 2 u^alpha (1+u)^N ; degeneracies 2*C(N,k) ===")
for N in [4,6]:
    from math import comb
    print(f"   N={N}: 2*C(N,k) = {[2*comb(N,k) for k in range(N+1)]}")
