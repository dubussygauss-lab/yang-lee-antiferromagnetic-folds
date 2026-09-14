import numpy as np, itertools
def build(L):
    C=np.array(list(itertools.product([1,-1],repeat=L)))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=(C==1).sum(1)
    inter=(C[:,None,:]==C[None,:,:]).sum(2)
    return intra,up,inter
def F_at(L,N,a,zs):
    intra,up,inter=build(L); S=len(intra)
    out=[]
    for z in zs:
        T=(a**(inter+intra[None,:]))*(z**up[None,:])
        M=np.linalg.matrix_power(T,N)
        out.append(np.trace(M))
    return np.array(out)
print("=== verify the (6,8) claim: does G have w^3 at a=i, i.e. (z^2+1)^3 | F(i,z)? ===")
for (L,N) in [(6,8),(2,4),(3,4),(4,4),(2,6),(6,4),(4,6)]:
    Ns=L*N; M=1
    while M<Ns+2: M*=2
    zs=np.exp(2j*np.pi*np.arange(M)/M)
    vals=F_at(L,N,1j,zs)
    co=np.fft.ifft(vals)            # coefficients c_k of F(i,z)=sum c_k z^k
    co=co[:Ns+1]
    p=np.trim_zeros(co[::-1],'f')   # numpy order: highest first
    # divide by (z^2+1) repeatedly
    k=0; q=p.copy()
    while True:
        qq,r=np.polydiv(q,np.array([1.0,0.0,1.0],dtype=complex))
        if np.max(np.abs(r))<1e-6*max(1.0,np.max(np.abs(q))): q=qq; k+=1
        else: break
        if len(q)<3: break
    print(f"  L={L} N={N}: deg_z F(i,.) = {len(p)-1},  (z^2+1)^k divides with k = {k}"
          f"   -> w=0 root of G has multiplicity {k}")
