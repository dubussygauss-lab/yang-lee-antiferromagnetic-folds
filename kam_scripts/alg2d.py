import sympy as sp, itertools
al,ze,mu = sp.symbols('alpha zeta mu')     # alpha=a^{1/2}, zeta=z^{1/2}

def T_strip(L, periodic=False):
    cfg=list(itertools.product([1,-1],repeat=L))
    def row(c): return sum(c[i]*c[(i+1)%L] for i in range(L)) if periodic \
                 else sum(c[i]*c[i+1] for i in range(L-1))
    M=sp.zeros(len(cfg),len(cfg))
    for i,s in enumerate(cfg):
        for j,t in enumerate(cfg):
            inter=sum(s[m]*t[m] for m in range(L))
            ea=sp.Rational(inter,1)+sp.Rational(row(s)+row(t),2)     # exponent of alpha
            ez=sp.Rational(sum(s)+sum(t),2)                          # exponent of zeta
            M[i,j]=al**ea*ze**ez
    return M, cfg

for L in [2,3]:
    T,cfg=T_strip(L)
    n=len(cfg)
    # clear negative powers (overall monomial: does not change the degeneracy locus)
    T2=sp.simplify(sp.expand(T*al**(L)*ze**(L)))
    ch=sp.expand(sp.det(sp.Matrix(n,n,lambda i,j: (mu if i==j else 0))-T2))
    ch=sp.Poly(sp.expand(ch),mu)
    D=sp.factor(sp.discriminant(ch.as_expr(),mu))
    print(f"=== L={L} (free transverse), {n}x{n} transfer matrix ===")
    print("  discriminant of char.poly in mu, factored:")
    for f,e in sp.factor_list(D)[1]:
        print(f"     [{e}]  {sp.simplify(f)}")
    print()
