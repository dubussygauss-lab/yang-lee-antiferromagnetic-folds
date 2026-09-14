import sympy as sp, time
ax,ay,z=sp.symbols('a_x a_y z')

def Zaniso(L,N):
    """L x N cylinder, free in L, periodic in N; ax = vertical bonds, ay = horizontal."""
    Ns=L*N; Nbx=(L-1)*N; Nby=L*N; coef={}
    for bits in range(2**Ns):
        s=[1-2*((bits>>k)&1) for k in range(Ns)]
        Ex=Ey=0
        for i in range(N):
            for j in range(L):
                if j+1<L: Ex+= s[i*L+j]*s[i*L+j+1]
                Ey+= s[i*L+j]*s[((i+1)%N)*L+j]
        M=sum(s)
        k=((Ex+Nbx)//2,(Ey+Nby)//2,(M+Ns)//2)
        coef[k]=coef.get(k,0)+1
    return sp.expand(sum(c*ax**i*ay**j*z**m for (i,j,m),c in coef.items()))

for (L,N) in [(2,3),(2,4)]:
    t0=time.time(); F=Zaniso(L,N)
    print(f"=== L={L} N={N}: deg (a_x,a_y,z) = "
          f"({sp.degree(F,ax)},{sp.degree(F,ay)},{sp.degree(F,z)})  terms={len(F.args)}  [{time.time()-t0:.1f}s]")
    print("   check ax=ay=1 :", sp.factor(F.subs({ax:1,ay:1})))
    Fz=sp.diff(F,z); Fzz=sp.diff(F,z,2)
    t0=time.time()
    A=sp.factor(sp.resultant(F,Fz,z))      # discriminant curve Delta(ax,ay)
    B=sp.factor(sp.resultant(Fz,Fzz,z))
    G=sp.gcd(sp.Poly(A,ax,ay),sp.Poly(B,ax,ay)).as_expr()
    print(f"   Res_z(F,F_z) factors: {[ (sp.factor(f),e) for f,e in sp.factor_list(A)[1] ][:4]} ...")
    print(f"   gcd(Res(F,F_z),Res(F_z,F_zz)) = {sp.factor(G)}   [{time.time()-t0:.0f}s]")
    sp.pickling=None
    import pickle; pickle.dump(sp.srepr(F),open(f'Faniso_{L}_{N}.pkl','wb'))
