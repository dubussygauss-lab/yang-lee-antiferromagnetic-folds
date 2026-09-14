import numpy as np, sympy as sp
from sympl import symplectic, order_F2
x=sp.Symbol('x')
def charpoly_F2(S):
    M=sp.Matrix(np.array(S,dtype=int))
    p=sp.Poly(M.charpoly(x).as_expr(),x)
    return sp.Poly([int(c)%2 for c in p.all_coeffs()],x,modulus=2)
def minpoly_F2(S):
    n=len(S); I=np.eye(n,dtype=np.int8)
    # build Krylov / use sympy over GF(2)
    M=sp.Matrix(np.array(S,dtype=int))
    cp=charpoly_F2(S)
    facs=sp.factor_list(cp.as_expr(),modulus=2)[1]
    # minimal poly: smallest exponents e_i such that prod p_i^{e_i}(S)=0
    # direct: test divisors by evaluating
    def evalpoly(poly):
        co=[int(c)%2 for c in sp.Poly(poly,x).all_coeffs()]
        R=np.zeros((n,n),dtype=np.int8)
        for c in co: R=(R@S + c*I)%2
        return R
    from itertools import product
    mults=[m for f,m in facs]
    best=None
    for ex in product(*[range(1,m+1) for m in mults]):
        q=1
        for (f,_),e in zip(facs,ex): q*= f**e
        if np.all(evalpoly(sp.expand(q))%2==0):
            d=sp.degree(sp.expand(q),x)
            if best is None or d<best[0]: best=(d,sp.factor(sp.expand(q),modulus=2),ex)
    return cp,facs,best
print("=== minimal polynomial of S_L over F2 ===")
for L in range(2,8):
    S=symplectic(L)
    cp,facs,best=minpoly_F2(S)
    r=order_F2(S)
    print(f"\n  L={L}:  ord(S)={r}")
    print(f"    charpoly  = {sp.factor(cp.as_expr(),modulus=2)}")
    print(f"    minpoly   = {best[1]}   (deg {best[0]}, exps {best[2]})")
