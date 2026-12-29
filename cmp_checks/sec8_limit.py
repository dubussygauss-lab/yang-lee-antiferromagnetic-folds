# Checks for Section 8: expansion identity, matching polynomial limit, reality/simplicity, O(tau) correction, rotation to ferromagnet
import itertools, sympy as sp, mpmath as mp
mp.mp.dps=40
def graph(L,N):
    e=[]
    for i in range(L):
        for j in range(N):
            e.append((i*N+j,i*N+(j+1)%N))
            if i+1<L: e.append((i*N+j,(i+1)*N+j))
    return L*N,e
def Fpoly(L,N):
    V,e=graph(L,N); a,z=sp.symbols('a z'); c={}
    for s in range(1<<V):
        A=sum(1 for (p,q) in e if ((s>>p)^(s>>q))&1==0); k=bin(s).count('1')
        c[(A,k)]=c.get((A,k),0)+1
    return sp.Poly(sum(n*a**A*z**k for (A,k),n in c.items()),a,z),a,z
def subgraph_data(L,N):
    V,e=graph(L,N); d={}
    for m in range(1<<len(e)):
        deg=[0]*V; h=0
        for i,(p,q) in enumerate(e):
            if m>>i&1: deg[p]+=1; deg[q]+=1; h+=1
        o=sum(x&1 for x in deg); d[(h,o)]=d.get((h,o),0)+1
    return V,len(e),d
for (L,N) in [(2,4),(1,6),(3,3)]:
    P,a,z=Fpoly(L,N); V,E,d=subgraph_data(L,N)
    x=sp.symbols('x')
    mu=sum((-1)**h*n*x**(V-2*h) for (h,o),n in d.items() if o==2*h)
    # identity (8.4) at random numerical points
    for av,uv in [(mp.mpf('0.37'),mp.mpc('0.3','0.2')),(mp.mpf('1.9'),mp.mpc('-0.4','1.1'))]:
        tau=(1-av)/(1+av)
        lhs=sum(mp.mpf(int(cf))*av**A*(-mp.e**uv)**k for (A,k),cf in P.terms())
        rhs=(-2*mp.e**(uv/2))**V*((1+av)/2)**E*sum(n*(-tau)**h*mp.sinh(uv/2)**(V-o)*mp.cosh(uv/2)**o for (h,o),n in d.items())
        assert abs(lhs/rhs-1)<mp.mpf(10)**-30
    xs=sorted(mp.polyroots([mp.mpf(int(c)) for c in sp.Poly(mu,x).all_coeffs()],maxsteps=500,extraprec=200),key=lambda r:r.real)
    assert all(abs(r.imag)<1e-25 for r in xs); xs=[r.real for r in xs]
    gap=min(xs[i+1]-xs[i] for i in range(V-1))
    print(f"L={L} N={N}: mu =",sp.Poly(mu,x).as_expr(),"\n  max|x|=%.6f (2sqrt(D-1)=%.4f) min gap=%.4f"%(float(max(xs)),2*mp.sqrt((4 if L>=3 else 3 if L==2 else 2)-1),float(gap)))
    for av in ['0.999','0.99','1.001','1.01']:
        av=mp.mpf(av); tau=(1-av)/(1+av)
        co=[0]*(V+1)
        for (A,k),cf in P.terms(): co[V-k]+=mp.mpf(int(cf))*av**A
        zs=mp.polyroots(co,maxsteps=2000,extraprec=400)
        if av<1:
            assert all(abs(r.imag)<1e-20 and r.real<0 for r in zs)
            xi=sorted(mp.log(-r.real)/(2*mp.sqrt(tau)) for r in zs)
        else:
            assert all(abs(abs(r)-1)<1e-20 for r in zs)
            th=[mp.arg(-r) for r in zs]; xi=sorted(t/(2*mp.sqrt(-tau)) for t in th)
        err=max(abs(xi[i]-xs[i]) for i in range(V))
        print("  a=%s tau=%+.2e  max|xi_j-x_j|=%.3e  ratio/|tau|=%.3f"%(mp.nstr(av,5),float(tau),float(err),float(err/abs(tau))))
