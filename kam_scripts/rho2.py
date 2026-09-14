import numpy as np, itertools
def setup(L):
    C=np.array(list(itertools.product([1,-1],repeat=L)))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=(C==1).sum(1); inter=(C[:,None,:]==C[None,:,:]).sum(2)
    return C,intra,up,inter
def F_general(L,N,a,z,drop=None):
    """drop = ('v',i,j) delete vertical edge (i,j)-(i+1,j); ('h',i,j) delete (i,j)-(i,j+1)"""
    C,intra,up,inter=setup(L); S=len(C)
    def Tmat(step):
        it=intra.copy().astype(float); ie=inter.copy().astype(float)
        if drop is not None and drop[0]=='h' and drop[1]==(step+1)%N:
            j=drop[2]; it=it-(C[:,j]==C[:,j+1]).astype(float)
        if drop is not None and drop[0]=='v' and drop[1]==step:
            j=drop[2]; ie=ie-(C[:,None,j]==C[None,:,j]).astype(float)
        return (a**(ie+it[None,:]))*(z**up[None,:])
    M=np.eye(S,dtype=complex)
    for st in range(N): M=M@Tmat(st)
    return np.trace(M)
def coeffs(L,N,a):
    Ns=L*N; M=1
    while M<2*Ns+4: M*=2
    zs=np.exp(2j*np.pi*np.arange(M)/M)
    v=np.array([F_general(L,N,a,z) for z in zs])
    c=np.fft.ifft(v)
    return np.array([c[(-m)%M] for m in range(Ns+1)])
def nreal_neg(L,N,a):
    c=coeffs(L,N,a); r=np.roots(np.trim_zeros(c[::-1],'f'))
    return int(np.sum((np.abs(r.imag)<1e-7*np.maximum(np.abs(r),1))&(r.real<0))), r
print("=== locate collisions by the change in the real-negative count, then compute rho ===")
for (L,N) in [(4,4),(5,4)]:
    xs=np.linspace(0.97,0.05,120)
    prev,_=nreal_neg(L,N,xs[0]); brk=[]
    for x in xs[1:]:
        n,_=nreal_neg(L,N,x)
        if n!=prev: brk.append((x,prev,n)); prev=n
    print(f"\n  L={L} N={N}: count changes at a ~ {[round(b[0],4) for b in brk]}  ({[ (b[1],b[2]) for b in brk]})")
    for (xb,n1,n2) in brk:
        lo,hi=xb,xb+ (xs[0]-xs[1])
        for _ in range(60):
            mid=0.5*(lo+hi); n,_=nreal_neg(L,N,mid)
            if n==n2: lo=mid
            else: hi=mid
        a0=0.5*(lo+hi)
        _,r=nreal_neg(L,N,a0)
        rs=sorted(r,key=lambda t:t.real)
        d,z0=min(((abs(rs[i]-rs[i+1]),0.5*(rs[i]+rs[i+1])) for i in range(len(rs)-1)),key=lambda p:p[0])
        ed=[('h',i,j) for i in range(N) for j in range(L-1)]+[('v',i,j) for i in range(N) for j in range(L)]
        vals=[F_general(L,N,a0,z0,drop=e) for e in ed]
        S=sum(vals); T=sum(abs(v) for v in vals)
        orb={}
        for e,v in zip(ed,vals): orb.setdefault((e[0],e[2]),[]).append(v)
        print(f"    a0={a0:.8f}  z0={z0:.6f}  sep={d:.1e}   rho = {abs(S)/T:.4f}")
        print(f"       per-orbit: "+", ".join(f"{k}:{np.mean(v).real:+.4g}" for k,v in orb.items()),flush=True)
