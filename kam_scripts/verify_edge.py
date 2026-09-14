import sympy as sp, numpy as np, itertools
a,z=sp.symbols('a z')
def edges(L,N):
    E=[]
    for i in range(N):
        for j in range(L):
            if j+1<L: E.append(((i,j),(i,j+1)))
            E.append(((i,j),((i+1)%N,j)))
    return E
def Fpoly(L,N,drop=None):
    E=edges(L,N); E=[e for k,e in enumerate(E) if k!=drop]
    Ns=L*N; idx={(i,j):i*L+j for i in range(N) for j in range(L)}
    tot=0
    for bits in range(2**Ns):
        s=[1-2*((bits>>k)&1) for k in range(Ns)]
        A=sum(1 for (u,v) in E if s[idx[u]]==s[idx[v]])
        m=sum(1 for x in s if x==1)
        tot+= a**A * z**m
    return sp.expand(tot)
L,N=2,4
F=Fpoly(L,N); nE=len(edges(L,N))
Fd=[Fpoly(L,N,drop=k) for k in range(nE)]
print(f"=== identity check:  F_a = sum_e F_(Gamma-e) / (1-a)   AT A ZERO of F ===")
# fold point of (2,4)
a0=sp.Float('0.4627552642',20)
co=[sp.N(c.subs(a,a0),30) for c in sp.Poly(F,z).all_coeffs()]
import mpmath as mp; mp.mp.dps=30
rts=mp.polyroots([mp.mpf(str(c)) for c in co],maxsteps=500,extraprec=500)
# the colliding pair: the double root
rts=sorted(rts,key=lambda t:mp.re(t))
# find the near-double root
best=None
for i in range(len(rts)-1):
    d=abs(rts[i]-rts[i+1])
    if best is None or d<best[0]: best=(d,rts[i])
z0=best[1]; print(f"   double root z0 = {mp.nstr(z0,12)}  (separation {mp.nstr(best[0],3)})")
fa=sp.lambdify((a,z),sp.diff(F,a),'mpmath')
lhs=fa(mp.mpf(str(a0)),z0)
rhs=sum(sp.lambdify((a,z),g,'mpmath')(mp.mpf(str(a0)),z0) for g in Fd)/(1-mp.mpf(str(a0)))
print(f"   F_a(a0,z0)            = {mp.nstr(lhs,12)}")
print(f"   sum_e F_(G-e)/(1-a0)  = {mp.nstr(rhs,12)}")
print(f"   relative difference   = {mp.nstr(abs(lhs-rhs)/abs(lhs),3)}")
print(f"\n   per-edge F_(G-e)(a0,z0), all {nE} edges:")
vals=[sp.lambdify((a,z),g,'mpmath')(mp.mpf(str(a0)),z0) for g in Fd]
print("   ",[mp.nstr(v,8) for v in vals[:6]])
print(f"   all equal (edge-transitive Q_3)? {max(abs(v-vals[0]) for v in vals)/abs(vals[0]) < 1e-20}")
