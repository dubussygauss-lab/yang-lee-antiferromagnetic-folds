from kw import *
import sympy as sp
rng = np.random.default_rng(7)
for (L,N) in [(2,4),(3,4),(2,6)]:
    F,Ns,mE = F_poly(L,N); n=Ns//2
    G = G_poly(F,n); PG=Poly(G,w)
    G2 = sp.expand(PG.eval(2)); Gm2 = sp.expand(PG.eval(-2))
    V,E,idx = cylinder(L,N)
    tt = (a-1)/(a+1)
    # even/odd generating polynomials symbolically in t
    Et = sp.expand(even_gen(L,N,[t]*mE)); Ot = sp.expand(odd_gen(L,N,[t]*mE))
    pref = ((a+1)/2)**mE * 2**Ns
    c1 = sp.simplify(G2 - pref*Et.subs(t,tt))
    c2 = sp.simplify(Gm2 - (-1)**n * pref*Ot.subs(t,tt))
    print((L,N), 'G(a,2)=pref*E(t):', c1==0, '  G(a,-2)=(-1)^n pref*O(t):', c2==0)
    # sign-flip-on-matching representation: sum_sigma a^A (-1)^{A_gamma}
    gam = perfect_matching_rungs(L,N)
    assert len(gam)==n and len(set(sum(([E[k][0],E[k][1]] for k in gam),[])))==Ns, 'not a perfect matching'
    confs = ((np.arange(2**Ns)[:,None] >> np.arange(Ns)) & 1)
    S = 0
    for c in confs:
        A = sum(int(c[u]==c[v]) for (u,v) in E); Ag = sum(int(c[E[k][0]]==c[E[k][1]]) for k in gam)
        S += (-1)**Ag * a**A
    print('      G(a,-2) = F_Gamma(a off gamma, -a on gamma; z=1):', sp.expand(S - Gm2)==0)
    # O(t) = t^n E(t_gamma) with 1/t on gamma  (numerical, two matchings)
    for trial in range(2):
        tv = complex(rng.normal(), rng.normal())*0.4
        tw = [1/tv if k in gam else tv for k in range(mE)]
        lhs = complex(Ot.subs(t,tv)); rhs = tv**n * even_gen(L,N,tw)
        Lam,D,_ = kac_ward(L,N,dict(enumerate(tw)))
        det = np.linalg.det(np.eye(len(D))-Lam)
        print('      O(t)=t^n E(t_gamma):', abs(lhs-rhs)<1e-9*abs(lhs), '  O(t)^2 = t^{2n} det(I-Lam(t_gamma)):', abs(lhs**2 - tv**(2*n)*det)<1e-9*abs(lhs**2))
    # factorisation and real roots of G(a,-2), palindromy
    fac = sp.factor_list(Gm2)
    print('      factor_list G(a,-2):', fac[0], [(str(f), e) for f,e in fac[1]])
    print('      palindromic: G(a,-2) == (-1)^n a^|E| G(1/a,-2):', sp.simplify(Gm2 - (-1)**n * a**mE * Gm2.subs(a,1/a))==0)
    rr = [r for r in sp.Poly(Gm2,a).real_roots()]
    print('      real roots of G(a,-2):', [sp.N(r,12) for r in rr])
    print('      G(a,2) real roots:', [sp.N(r,12) for r in sp.Poly(G2,a).real_roots()])
