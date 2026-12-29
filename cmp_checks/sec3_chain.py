# Checks for Sections 2-3: relation Z <-> F, and the single-chain factorization
import sympy as sp, itertools, mpmath as mp
a,z,w=sp.symbols('a z w')
for N in (4,6,8):
    n=N//2; F=0
    for s in itertools.product([0,1],repeat=N):
        F+=a**sum(s[j]==s[(j+1)%N] for j in range(N))*z**sum(s)
    F=sp.expand(F)
    T=sp.Matrix([[a,z],[1,a*z]]); assert sp.expand((T**N).trace()-F)==0
    c=[sp.cos(sp.pi*(2*k-1)/(2*N))**2 for k in range(1,n+1)]
    G=a**N*sp.prod([w+2+4*ck*(1-a**2)/a**2 for ck in c])
    P=sp.expand(sp.simplify(z**n*G.subs(w,z+1/z)))
    d=sp.expand(P-F); ok=all(abs(sp.N(co,30))<1e-25 for co in sp.Poly(d,a,z).coeffs()) if d!=0 else True
    print(f"N={N}: tr T^N = F ok; F = z^n G(a,z+1/z) with the product formula: {ok}")
# Z = e^{beta|J|E - beta h LN} F  on a 2x4 lattice at random beta, J, h
import random, math
L,N=2,4; bonds=[]
for i in range(L):
    for j in range(N):
        bonds.append((i*N+j,i*N+(j+1)%N))
        if i+1<L: bonds.append((i*N+j,(i+1)*N+j))
b,J,h=0.7,1.3,0.45; Z=0; Fv=0; av=math.exp(-2*b*J); zv=math.exp(2*b*h)
for s in itertools.product([1,-1],repeat=L*N):
    Z+=math.exp(-b*(J*sum(s[p]*s[q] for p,q in bonds)-h*sum(s)))
    Fv+=av**sum(s[p]==s[q] for p,q in bonds)*zv**sum(1 for x in s if x==1)
print('Z / (e^{bJE - bhLN} F) =',Z/(math.exp(b*J*len(bonds)-b*h*L*N)*Fv))
