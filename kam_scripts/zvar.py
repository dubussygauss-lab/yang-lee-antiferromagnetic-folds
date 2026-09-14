import sympy as sp, itertools, time
a,z=sp.symbols('a z')

def Zpoly(L,N):
    """exact partition function of an L x N cylinder (free in L, periodic in N)
       as a genuine polynomial:  Ztilde = sum_cfg a^{(E+Nb)/2} z^{(M+Ns)/2}."""
    Ns=L*N; Nb=(L-1)*N + L*N
    coef={}
    for bits in range(2**Ns):
        s=[1-2*((bits>>k)&1) for k in range(Ns)]      # s[i*L+j]
        E=0
        for i in range(N):
            for j in range(L):
                if j+1<L: E+= s[i*L+j]*s[i*L+j+1]     # vertical (within column)
                E+= s[i*L+j]*s[((i+1)%N)*L+j]         # horizontal (to next column)
        M=sum(s)
        key=((E+Nb)//2,(M+Ns)//2)
        coef[key]=coef.get(key,0)+1
    return sp.Poly(sum(c*a**i*z**j for (i,j),c in coef.items()),a,z), Nb, Ns

print("=== build Ztilde and check it factors/behaves ===")
for (L,N) in [(1,4),(2,3),(2,4)]:
    t0=time.time(); P,Nb,Ns=Zpoly(L,N)
    print(f"  L={L} N={N}: deg_a={sp.degree(P.as_expr(),a)} deg_z={sp.degree(P.as_expr(),z)}"
          f"  terms={len(P.terms())}  [{time.time()-t0:.1f}s]")
    # sanity: at a=1 (infinite T) Z = (sum_s z^{...})^{Ns} -> should be (1+z)^{Ns}
    print("     Ztilde(a=1,z) =", sp.factor(P.as_expr().subs(a,1)))
