import numpy as np, itertools
def coeffs(L,N,a):
    Ns=L*N
    C=np.array(list(itertools.product([1,-1],repeat=L)))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=(C==1).sum(1); inter=(C[:,None,:]==C[None,:,:]).sum(2)
    M=1
    while M<2*Ns+4: M*=2
    vals=np.empty(M,dtype=complex)
    for j in range(M):
        z=np.exp(2j*np.pi*j/M)
        vals[j]=np.trace(np.linalg.matrix_power((a**(inter+intra[None,:]))*(z**up[None,:]),N))
    c=np.fft.ifft(vals)
    return np.array([c[(-m)%M] for m in range(Ns+1)])   # INDEX FIX
print("=== multiplicity of z=+-i as a root of F(i,z)  ->  multiplicity of w=0 in G(i,.) ===")
for (L,N) in [(2,4),(3,4),(4,4),(2,6),(5,4),(3,6),(6,4),(4,6),(2,8),(3,8),(6,8)]:
    c=coeffs(L,N,1j)
    p=c[::-1]
    sc=np.max(np.abs(p))
    k=0
    while len(p)>=3:
        q,r=np.polydiv(p,np.array([1,0,1],dtype=complex))
        if np.max(np.abs(r))<1e-6*sc: p=q; k+=1
        else: break
    print(f"  L={L} N={N}: deg {len(c)-1}, scale {sc:.2e},  (z^2+1)^{k} | F(i,z)   ->  w=0 mult in G = {k}"
          f"   => (a^2+1)^{max(0,2*(k-1)) if k>0 else 0}-ish in disc_w G")
