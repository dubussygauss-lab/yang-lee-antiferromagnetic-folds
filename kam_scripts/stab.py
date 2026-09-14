import numpy as np, itertools
from clifford import U_of
from sympl import symplectic
def rank_F2(A):
    A=A.copy()%2; m,n=A.shape; r=0
    for c in range(n):
        p=None
        for i in range(r,m):
            if A[i,c]: p=i; break
        if p is None: continue
        A[[r,p]]=A[[p,r]]
        for i in range(m):
            if i!=r and A[i,c]: A[i]=(A[i]+A[r])%2
        r+=1
    return r
print("=== check  |tr U^N|^2 = 2^L * 2^k  (k = dim ker(S^N - I))  or 0 ===")
print("   L   N   k=dim ker(S^N-I)   |tr U^N|      2^((L+k)/2)   zero?")
for L in range(2,8):
    U=U_of(L); S=symplectic(L); I2=np.eye(2*L,dtype=np.int8)
    M=np.eye(1<<L,dtype=complex); A=S.copy()%2
    for N in range(1,13):
        M=M@U; 
        k=2*L-rank_F2((A-I2)%2)
        t=abs(np.trace(M))
        pred=2**((L+k)/2)
        z = t<1e-8
        flag = "ZERO" if z else ("OK" if abs(t-pred)<1e-6 else f"*** {pred:.4f}")
        if N<=8: print(f"   {L:2d} {N:3d}       {k:3d}        {t:10.6f}    {pred:10.4f}   {flag}")
        A=(A@S)%2
    print()
