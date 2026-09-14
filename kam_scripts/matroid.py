import sympy as sp, itertools
a,z,w=sp.symbols('a z w')
def Fgraph(V,E):
    tot=0
    for bits in range(2**V):
        s=[1-2*((bits>>k)&1) for k in range(V)]
        A=sum(1 for (u,v) in E if s[u]==s[v])
        tot+= a**A * z**sum(1 for x in s if x==1)
    return sp.expand(tot)
def cyl(L,N):
    V=L*N; idx=lambda i,j:i*L+j
    E=[]
    for i in range(N):
        for j in range(L):
            if j+1<L: E.append((idx(i,j),idx(i,j+1)))
            E.append((idx(i,j),idx((i+1)%N,j)))
    return V,E
def contract(V,E,e):
    u,v=e; m={}
    k=0
    for x in range(V):
        if x==v: continue
        m[x]=k; k+=1
    m[v]=m[u]
    EE=[(m[p],m[q]) for (p,q) in E if not (p,q)==(u,v) and not (q,p)==(u,v)]
    return k,EE
print("=== identity 1:  F_a = sum_e F_{Gamma/e}   (at every point) ===")
for (L,N) in [(2,3),(2,4)]:
    V,E=cyl(L,N); F=Fgraph(V,E)
    S=0
    for e in E:
        Vc,Ec=contract(V,E,e)
        S+=Fgraph(Vc,Ec)
    print(f"   L={L} N={N}:  F_a - sum_e F_(Gamma/e) = {sp.simplify(sp.diff(F,a)-sp.expand(S))}")
print("\n=== identity 2:  disc_z F = G(a,2) G(a,-2) (disc_w G)^2 ===")
for (L,N) in [(2,3),(2,4)]:
    V,E=cyl(L,N); F=Fgraph(V,E); n=V//2
    # G via w = z+1/z  (F palindromic)
    P=sp.Poly(F,z); co=P.all_coeffs()[::-1]
    # build G by Chebyshev-like recursion  z^k+z^-k = p_k(w)
    p=[sp.Integer(2), w]
    for k in range(2,n+1): p.append(sp.expand(w*p[-1]-p[-2]))
    G=sp.expand(co[n]*1 + sum(co[n+k]*p[k] for k in range(1,n+1)))
    lhs=sp.factor(sp.discriminant(F,z))
    rhs=sp.factor(sp.expand(G.subs(w,2)*G.subs(w,-2)*sp.discriminant(G,w)**2))
    print(f"   L={L} N={N}:  match = {sp.simplify(lhs-rhs)==0}")
