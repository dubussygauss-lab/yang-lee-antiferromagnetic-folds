import numpy as np, itertools
from check68 import build
def coeffs_at_a(L,N,a,M=None):
    intra,up,inter=build(L); Ns=L*N
    if M is None:
        M=1
        while M<2*Ns+4: M*=2
    zs=np.exp(2j*np.pi*np.arange(M)/M)
    vals=np.array([np.trace(np.linalg.matrix_power((a**(inter+intra[None,:]))*(z**up[None,:]),N)) for z in zs])
    c=np.fft.ifft(vals)[:Ns+1]
    # coefficients are Gaussian integers (a=i): round
    return np.round(c.real)+1j*np.round(c.imag), np.max(np.abs(c-(np.round(c.real)+1j*np.round(c.imag))))
print("=== multiplicity of w=0 (i.e. z=+-i) as a root of G(i,.) ===")
for (L,N) in [(2,4),(3,4),(4,4),(2,6),(6,4),(4,6),(3,6),(5,4),(6,8)]:
    c,err=coeffs_at_a(L,N,1j)
    p=c[::-1]  # highest degree first
    p=np.trim_zeros(p,'f')
    k=0
    while len(p)>=3:
        q,r=np.polydiv(p,np.array([1,0,1],dtype=complex))
        if np.max(np.abs(r))<1e-3: p=np.round(q.real)+1j*np.round(q.imag); k+=1
        else: break
    print(f"  L={L} N={N}: rounding error {err:.1e},  (z^2+1)^{k} divides F(i,z)  ->  w=0 multiplicity in G = {k}")
