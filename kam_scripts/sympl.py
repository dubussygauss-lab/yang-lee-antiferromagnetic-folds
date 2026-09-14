import numpy as np, itertools
from clifford import U_of
def pauli_label(M,L,tol=1e-7):
    """M = phase * X^x Z^z ; read x from the support of row 0, z from the signs."""
    n=1<<L
    row0=M[0]; j=int(np.argmax(np.abs(row0)))
    if abs(row0[j])<0.5: return None
    x=j                                   # X-part as a bit pattern
    ref=row0[j]
    z=0
    for b in range(L):
        r=1<<b
        v=M[r, r^x]/ref
        if abs(v-1)<tol: s=0
        elif abs(v+1)<tol: s=1
        else: return None
        z|= s<<b
    # verify
    P=np.zeros((n,n),dtype=complex)
    for r in range(n): P[r, r^x]=(-1)**bin(r&z).count('1')
    if np.max(np.abs(M-ref*P))>1e-6: return None
    return x,z
def symplectic(L):
    U=U_of(L); n=1<<L; S=np.zeros((2*L,2*L),dtype=np.int8)
    for j in range(L):
        for t,(xx,zz) in enumerate([(1<<j,0),(0,1<<j)]):
            P=np.zeros((n,n),dtype=complex)
            for r in range(n): P[r, r^xx]=(-1)**bin(r&zz).count('1')
            lab=pauli_label(U@P@U.conj().T,L)
            if lab is None: return None
            x,z=lab
            col=j if t==0 else L+j
            for b in range(L):
                S[b,col]=(x>>b)&1; S[L+b,col]=(z>>b)&1
    return S
def order_F2(S):
    A=S.copy()%2; I=np.eye(len(S),dtype=np.int8)
    for k in range(1,5000):
        if np.array_equal(A,I): return k
        A=(A@S)%2
    return None
print("=== symplectic representation and order ===")
print("   L   ord(S) in Sp(2L,F2)   projective ord(U)   m(L)   m / ord(S)")
obs={2:(6,12),3:(24,24),4:(12,12),5:(30,120),6:(48,48),7:(18,72)}
for L in range(2,8):
    S=symplectic(L)
    if S is None: print(f"   {L}: label extraction failed"); continue
    r=order_F2(S); k,m=obs[L]
    print(f"   {L:2d}      {r:5d}               {k:5d}          {m:4d}     {m/r:.3f}")
