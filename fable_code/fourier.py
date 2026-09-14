from kw import *
def rotation_map(L,N):
    V,E,idx = cylinder(L,N)
    Lam,D,_ = kac_ward(L,N,{k:1.0 for k in range(len(E))})
    dindex = {(u,v):p for p,(u,v,k) in enumerate(D)}
    def rot(vtx):
        i,j = V[vtx]; return idx[((i+1)%N, j)]
    R = [dindex[(rot(u),rot(v))] for (u,v,k) in D]
    reps = [p for p,(u,v,k) in enumerate(D) if V[u][0]==0]
    return R, reps, D, V, E

def blocks(L,N,tw):
    Lam,D,E = kac_ward(L,N,tw)
    R,reps,D,V,E = rotation_map(L,N)
    nb = len(reps)
    out = []
    for k in range(N):
        B = np.zeros((nb,nb),dtype=complex)
        for r,p in enumerate(reps):
            for s,q in enumerate(reps):
                qq = q
                for m in range(N):
                    B[r,s] += Lam[p,qq]*np.exp(2j*np.pi*k*m/N)
                    qq = R[qq]
        out.append(B)
    return Lam, out

rng = np.random.default_rng(3)
for (L,N) in [(2,4),(3,4),(4,4),(2,6)]:
    V,E,idx = cylinder(L,N); mE=len(E); Ns=len(V); n=Ns//2
    tv = 0.37+0.11j
    # uniform
    Lam,bl = blocks(L,N,{k:tv for k in range(mE)})
    d = np.linalg.det(np.eye(len(Lam))-Lam); pb = np.prod([np.linalg.det(np.eye(len(b))-b) for b in bl])
    print((L,N),'uniform: block size',len(bl[0]),'x',len(bl),' det = prod of blocks:', abs(d-pb)<1e-9*abs(d))
    # twisted, rotation-invariant matching needs L even; for odd L use period-2 -> Z_{N/2}
    gam = perfect_matching_rungs(L,N)
    tw = {k:(1/tv if k in gam else tv) for k in range(mE)}
    if L%2==0:
        Lam,bl = blocks(L,N,tw)
        d = np.linalg.det(np.eye(len(Lam))-Lam); pb = np.prod([np.linalg.det(np.eye(len(b))-b) for b in bl])
        print('      twisted (rung matching, Z_N invariant): det = prod of blocks:', abs(d-pb)<1e-9*abs(d))
    else:
        print('      twisted: matching only Z_{N/2}-invariant for odd L (block size 4(2L-1)=%d, %d blocks)'%(4*(2*L-1), N//2))
    # trace reality check: phase products around closed nb walks are +-1
    Lam1,_,_ = kac_ward(L,N,{k:1.0 for k in range(mE)})
    tr = [np.trace(np.linalg.matrix_power(Lam1,k)) for k in range(1,9)]
    print('      tr Lam^k at t=1, k=1..8:', [ (round(x.real,6), round(x.imag,9)) for x in tr])
