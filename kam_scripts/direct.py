import numpy as np
def S_direct(L):
    """symplectic matrix over F2, built from the gates, size 2L x 2L.
       coords (x_0..x_{L-1}, z_0..z_{L-1}).
       sqrtX on site j : x_j += z_j      (from the inter-column factor)
       CZ on (j,j+1)   : z_{j+1}+=x_j, z_j+=x_{j+1}   (from intra)
       S gate on site j: z_j += x_j      (from the field)"""
    n=2*L; M=np.eye(n,dtype=np.int8)
    K=np.eye(n,dtype=np.int8)
    for j in range(L): K[j,L+j]^=1                 # x += z
    D=np.eye(n,dtype=np.int8)
    for j in range(L-1):
        D[L+j+1,j]^=1; D[L+j,j+1]^=1               # CZ
    for j in range(L): D[L+j,j]^=1                 # S gate
    return (D@K)%2
def order_F2(S):
    A=S.copy()%2; I=np.eye(len(S),dtype=np.int8)
    for k in range(1,20000):
        if np.array_equal(A,I): return k
        A=(A@S)%2
    return None
def charpoly_F2(S):
    import sympy as sp
    x=sp.Symbol('x'); n=len(S)
    M=sp.Matrix(n,n,lambda i,j:int(S[i,j]))
    p=sp.Poly((sp.eye(n)*x-M).det(),x,modulus=2)
    return p
print("   L   ord(S) direct   (extracted earlier)   char poly over F2 factored")
ext={2:6,3:12,4:12,5:30,6:24,7:18}
import sympy as sp
for L in range(2,13):
    S=S_direct(L); r=order_F2(S)
    tag=f"  {ext[L]:4d}  {'OK' if r==ext[L] else '***'}" if L in ext else "     -"
    try:
        p=charpoly_F2(S); f=sp.factor_list(p.as_expr(),modulus=2)
        fs="*".join((f"({sp.factor(b,modulus=2)})" if e==1 else f"({sp.factor(b,modulus=2)})^{e}") for b,e in f[1])
    except Exception as ex: fs=f"({type(ex).__name__})"
    print(f"   {L:2d}      {r:5d}      {tag}    {fs}",flush=True)
