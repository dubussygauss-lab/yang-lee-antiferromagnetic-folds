import numpy as np, sympy as sp
x=sp.Symbol('x')
def sqrtX(L):      # x -> x+z, z -> z   (per site)
    M=np.eye(2*L,dtype=np.int8)
    for j in range(L): M[j,L+j]=1
    return M
def Sgate(L):      # x -> x, z -> z+x
    M=np.eye(2*L,dtype=np.int8)
    for j in range(L): M[L+j,j]=1
    return M
def CZlayer(L):    # z_{j+1} += x_j ; z_j += x_{j+1}   (path, open chain)
    M=np.eye(2*L,dtype=np.int8)
    for j in range(L-1):
        M[L+j+1,j]=1; M[L+j,j+1]=1
    return M
def compose(L,order):
    M=np.eye(2*L,dtype=np.int8)
    for g in order: M=(g(L)@M)%2
    return M
def order_F2(S,cap=20000):
    A=S.copy()%2; I=np.eye(len(S),dtype=np.int8)
    for k in range(1,cap):
        if np.array_equal(A,I): return k
        A=(A@S)%2
    return None
obs={2:6,3:12,4:12,5:30,6:24,7:18}
print("=== find the gate order that reproduces ord(S) ===")
import itertools as it
names={sqrtX:'sqrtX',Sgate:'S',CZlayer:'CZ'}
for perm in it.permutations([sqrtX,Sgate,CZlayer]):
    got={L:order_F2(compose(L,perm)) for L in range(2,8)}
    tag="MATCH" if got==obs else ""
    print(f"   {[names[g] for g in perm]}: {got}  {tag}")
