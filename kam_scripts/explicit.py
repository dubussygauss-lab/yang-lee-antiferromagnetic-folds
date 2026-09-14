import numpy as np
from sympl import symplectic, order_F2
def S_layers(L, order_str):
    def sqrtX():
        M=np.eye(2*L,dtype=np.int8)
        for j in range(L): M[j,L+j]=1          # x += z
        return M
    def Sg():
        M=np.eye(2*L,dtype=np.int8)
        for j in range(L): M[L+j,j]=1          # z += x
        return M
    def CZ():
        M=np.eye(2*L,dtype=np.int8)
        for j in range(L-1):
            M[L+j+1,j]=1; M[L+j,j+1]=1
        return M
    d={'a':sqrtX(),'s':Sg(),'c':CZ()}
    M=np.eye(2*L,dtype=np.int8)
    for ch in order_str: M=(M@d[ch])%2
    return M
print("=== match the layer product against the extracted symplectic matrix ===")
for L in [2,3,4,5]:
    Sx=symplectic(L)
    hit=[o for o in ['acs','asc','cas','csa','sac','sca'] if np.array_equal(S_layers(L,o),Sx%2)]
    print(f"  L={L}: layer orders reproducing S: {hit}")
