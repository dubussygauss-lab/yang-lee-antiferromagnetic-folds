import sympy as sp, mpmath as mp, itertools
mp.mp.dps=80
a,z,x=sp.symbols('a z x')
from zvar import Zpoly
def edges(L,N):
    E=[]
    for i in range(N):
        for j in range(L):
            if j+1<L: E.append(((i,j),(i,j+1)))
            E.append(((i,j),((i+1)%N,j)))
    return E
def matching_poly(L,N):
    E=edges(L,N); Ns=L*N; m=[0]*(len(E)+1)
    for r in range(len(E)+1):
        cnt=0
        for M in itertools.combinations(E,r):
            vs=[v for e in M for v in e]
            if len(set(vs))==2*r: cnt+=1
        m[r]=cnt
        if cnt==0: break
    return sum((-1)**j*m[j]*x**(Ns-2*j) for j in range(len(m))), m
print("=== verify Proposition 6:  z_k(a) = -1 - sqrt(2(1-a)) x_k + O(1-a) ===")
for (L,N) in [(2,4),(3,4)]:
    mu,m=matching_poly(L,N); Ns=L*N
    xs=[complex(sp.N(r,40)) for r in sp.Poly(mu,x).all_roots()]
    allreal=all(abs(r.imag)<1e-25 for r in xs)
    print(f"\n  L={L} N={N}: matching numbers m_j = {m[:6]}...  all matching roots real (Heilmann-Lieb): {allreal}")
    P,_,_=Zpoly(L,N); F=P.as_expr()
    co=sp.Poly(F,z).all_coeffs()
    for eps in [1e-3,1e-5,1e-7]:
        av=sp.Rational(1)-sp.Rational(int(eps*10**9),10**9)
        c=[mp.mpf(str(sp.N(cc.subs(a,av),60))) for cc in co]
        r=mp.polyroots(c,maxsteps=2000,extraprec=2000)
        pred=sorted([-1-mp.sqrt(2*eps)*mp.mpf(xr.real) for xr in xs])
        got=sorted([mp.re(t) for t in r])
        dev=max(abs(g-p) for g,p in zip(got,pred))
        nre=sum(1 for t in r if abs(mp.im(t))<mp.mpf(10)**(-25)*max(abs(t),1))
        print(f"     1-a={eps:.0e}: max|z_k - predicted| = {float(dev):.3e}   (should scale like 1-a)"
              f"   real zeros {nre}/{len(r)}")
