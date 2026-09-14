import numpy as np, itertools, time
from fractions import Fraction
# drop = Ns - n(a->0) = 4 x (number of escape events).  Computable from the NEWTON POLYGON
# alone: c_m = min #aligned bonds with m up spins, degeneracies N(m); edge polynomials'
# non-real roots give the escapes.  No discriminant, no high-precision root finding.
def newton_drop(L,N):
    Ns=L*N; Nb=(L-1)*N+L*N
    best={}; deg={}
    for bits in range(2**Ns):
        s=[1-2*((bits>>k)&1) for k in range(Ns)]
        A=0
        for i in range(N):
            for j in range(L):
                if j+1<L: A+= (s[i*L+j]==s[i*L+j+1])
                A+= (s[i*L+j]==s[((i+1)%N)*L+j])
        m=sum(1 for x in s if x==1)
        if m not in best or A<best[m]: best[m]=A; deg[m]=1
        elif A==best[m]: deg[m]+=1
    pts=[(m,best[m]) for m in sorted(best)]
    hull=[]
    for p in pts:
        while len(hull)>=2 and (hull[-1][1]-hull[-2][1])*(p[0]-hull[-1][0])>=(p[1]-hull[-1][1])*(hull[-1][0]-hull[-2][0]):
            hull.pop()
        hull.append(p)
    nonreal=0; edges=[]
    for k in range(len(hull)-1):
        (m1,c1),(m2,c2)=hull[k],hull[k+1]
        sl=Fraction(c2-c1,m2-m1)
        co=[]
        for m in range(m1,m2+1):
            if m in best and Fraction(best[m])==c1+sl*(m-m1): co.append((m-m1,deg[m]))
            else: co.append((m-m1,0))
        p=np.zeros(m2-m1+1)
        for e,c in co: p[m2-m1-e]=c
        r=np.roots(p) if p[0]!=0 else np.roots(np.trim_zeros(p,'f'))
        nr=int(np.sum(np.abs(r.imag)>1e-9*np.maximum(np.abs(r),1)))
        nonreal+=nr; edges.append((m1,c1,m2,c2,len(r),nr))
    return Ns,nonreal,edges
print("   L  N   Ns   #non-real (a->0)   -> escape events   edges (len, #non-real)")
for (L,N) in [(2,3),(2,4),(2,5),(2,6),(2,7),(2,8),(2,9),(3,3),(3,4),(3,5),(3,6),(4,3),(4,4),(4,5),(5,4)]:
    if L*N>20: print(f"   {L}  {N}  {L*N:3d}   skipped (2^{L*N} too large)"); continue
    t0=time.time(); Ns,nr,ed=newton_drop(L,N)
    print(f"   {L}  {N}  {Ns:3d}        {nr:3d}              {nr//2:3d}        "
          +", ".join(f"({e[4]},{e[5]})" for e in ed)+f"   [{time.time()-t0:.0f}s]",flush=True)
