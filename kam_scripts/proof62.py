import sympy as sp, itertools, numpy as np
u,lam=sp.symbols('u lambda')
def hard_square_TM(w):
    """states = independent sets of the path P_w ; M[S,S'] = u^|S'| if S cap S' = empty"""
    st=[s for s in range(1<<w) if (s&(s<<1))==0]
    n=len(st)
    M=sp.zeros(n,n)
    for i,s in enumerate(st):
        for j,t in enumerate(st):
            if s&t: continue
            M[i,j]=u**bin(t).count('1')
    return M,st
print("=== the claim of 6.2, checked against the machine-derived matrices ===")
lam_=lam
prev={3: lam**2-lam-u,
      4: sp.expand(-(lam+u)*(-lam**2+lam*u+lam+u)),
      5: sp.expand((lam+u)*(lam**4-lam**3*u-lam**3-lam**2*u**3-3*lam**2*u**2-2*lam**2*u+lam*u**4-lam*u**2+u**4))}
for L in [2,3,4,5,6,7,8]:
    w=L-2
    if w<=0:
        print(f"  L={L}: interior empty -> no slope-4 edge (matches the degenerate 'lambda-1')"); continue
    M,st=hard_square_TM(w)
    cp=sp.factor(sp.expand(M.charpoly(lam).as_expr()))
    fib=[1,1,2,3,5,8,13,21,34,55][L]
    ok=(len(st)==fib)
    line=f"  L={L}: w={w}, states={len(st)} (F_L={fib}) {'OK' if ok else '***'}"
    if L in prev:
        same=sp.simplify(sp.expand(cp)-sp.expand(prev[L]))==0
        line+=f"   charpoly matches earlier machine result: {same}"
    print(line)
    if L<=4: print(f"      M(u) = {M.tolist()}"); print(f"      charpoly = {cp}")
print("\n=== independence-polynomial identity, direct check ===")
from dp import cm_Nm2
from fractions import Fraction
def indep_poly_cyl(w,N):
    M,_=hard_square_TM(w); return sp.expand((M**N).trace())
for L,N in [(3,4),(3,6),(4,4),(4,6),(5,4),(6,4)]:
    c,Nn=cm_Nm2(L,N); Nb=(L-1)*N+L*N
    alpha=max(m for m in range(len(c)) if int(c[m])==Nb-4*m)
    edge=sum(int(Nn[m])*u**m for m in range(alpha+1))
    got=indep_poly_cyl(L-2,N)
    trunc=sum(sp.Poly(got,u).coeff_monomial(u**k)*u**k for k in range(alpha+1))
    print(f"  L={L} N={N}: alpha={alpha}, c_m=Nb-4m holds up to m={alpha};  "
          f"edge poly == truncated independence polynomial: {sp.simplify(edge-trunc)==0}")
