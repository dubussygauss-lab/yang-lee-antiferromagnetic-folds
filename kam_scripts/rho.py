import sympy as sp, mpmath as mp, itertools, time
mp.mp.dps=50
a,z=sp.symbols('a z')
def edges(L,N):
    E=[]
    for i in range(N):
        for j in range(L):
            if j+1<L: E.append((('h',j),(i,j),(i,j+1)))      # horizontal (within column)
            E.append((('v',j),(i,j),((i+1)%N,j)))            # vertical (between columns)
    return E
def Fpoly(L,N,drop=None):
    E=edges(L,N); Ns=L*N; idx={(i,j):i*L+j for i in range(N) for j in range(L)}
    keep=[e for k,e in enumerate(E) if k!=drop]
    tot=0
    for bits in range(2**Ns):
        s=[1-2*((bits>>k)&1) for k in range(Ns)]
        A=sum(1 for (_,u,v) in keep if s[idx[u]]==s[idx[v]])
        tot+= a**A * z**sum(1 for x in s if x==1)
    return sp.expand(tot)
def collisions(L,N):
    F=Fpoly(L,N)
    D=sp.factor(sp.discriminant(F,z)); out=[]
    for f,e in sp.factor_list(D)[1]:
        f=sp.expand(f)
        if not f.has(a) or sp.degree(f,a)<1: continue
        if f in (a,a-1,a+1): continue
        for r in sp.Poly(f,a).real_roots():
            v=float(sp.N(r,20))
            if 0<v<1: out.append(v)
    return F,sorted(set(round(x,12) for x in out))
print("=== independent recomputation of the cancellation ratio rho ===")
print("  (L,N)    a0        z0(double)     #edges   rho = |sum|/sum| |   per-orbit d_ae G (scaled)")
for (L,N) in [(2,4),(2,6),(3,4),(4,4),(3,6)]:
    t0=time.time()
    F,a0s=collisions(L,N)
    nE=len(edges(L,N))
    Fd=[Fpoly(L,N,drop=k) for k in range(nE)]
    fd=[sp.lambdify((a,z),g,'mpmath') for g in Fd]
    co=sp.Poly(F,z).all_coeffs()
    for a0 in a0s:
        A0=mp.mpf(str(a0))
        cc=[mp.mpf(str(sp.N(c.subs(a,sp.Float(a0,25)),40))) for c in co]
        rts=mp.polyroots(cc,maxsteps=800,extraprec=800)
        rts=sorted(rts,key=lambda t:mp.re(t))
        d,z0=min(((abs(rts[i]-rts[i+1]),rts[i]) for i in range(len(rts)-1)),key=lambda p:p[0])
        vals=[f(A0,z0) for f in fd]
        S=sum(vals); T=sum(abs(v) for v in vals)
        # group by orbit label (edge type and row)
        lab=[e[0] for e in edges(L,N)]
        orb={}
        for l,v in zip(lab,vals): orb.setdefault(l,[]).append(v)
        rep={k:mp.nstr(sum(v)/len(v),4) for k,v in orb.items()}
        print(f"  ({L},{N})  {a0:.9f}  {mp.nstr(z0,8):>18}  {nE:4d}    rho = {float(abs(S)/T):.4f}    {rep}",flush=True)
    print(f"          [{time.time()-t0:.0f}s]")
