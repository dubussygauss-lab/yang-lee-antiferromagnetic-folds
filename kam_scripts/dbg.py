import numpy as np, itertools
L,N=3,4
C=np.array(list(itertools.product([1,-1],repeat=L)))
intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
up=(C==1).sum(1)
inter=(C[:,None,:]==C[None,:,:]).sum(2)
def Fdirect(a,z):
    T=(a**(inter+intra[None,:]))*(z**up[None,:])
    return np.trace(np.linalg.matrix_power(T,N))
# brute force ground truth
def Fbrute(a,z):
    Ns=L*N; tot=0
    for bits in range(2**Ns):
        s=[1-2*((bits>>k)&1) for k in range(Ns)]
        A=0
        for i in range(N):
            for j in range(L):
                if j+1<L: A+= (s[i*L+j]==s[i*L+j+1])
                A+= (s[i*L+j]==s[((i+1)%N)*L+j])
        m=sum(1 for x in s if x==1)
        tot+= a**A * z**m
    return tot
print("=== ground truth vs transfer matrix, L=3 N=4 ===")
for (a,z) in [(1j,1j),(1j,1.0),(2.0,3.0),(1j,-1j)]:
    d=Fdirect(a,z); b=Fbrute(a,z)
    print(f"  a={a}, z={z}:  TM = {d:.6e}   brute = {b:.6e}   diff = {abs(d-b):.2e}")
