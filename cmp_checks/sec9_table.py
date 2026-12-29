# Table 2: certified root isolation (Arb) just above and just below the tabulated collision.
from flint import fmpz_poly
def G(N,p,q):      # a=p/q ; integer polynomial in w proportional to G(a,w) for two chains
    S=[(0,0),(0,1),(1,0),(1,1)]
    T=[[fmpz_poly([0]*(t[0]+t[1])+[p**k*q**(3-k)]) for t in S for k in [int(t[0]==t[1])+int(s[0]==t[0])+int(s[1]==t[1])]] for s in S]
    mul=lambda A,B:[[sum((A[i][k]*B[k][j] for k in range(4)),fmpz_poly([0])) for j in range(4)] for i in range(4)]
    R=None;B=T;n=N
    while n:
        if n&1: R=B if R is None else mul(R,B)
        n>>=1
        if n: B=mul(B,B)
    F=sum((R[i][i] for i in range(4)),fmpz_poly([0])); c=[F[i] for i in range(2*N+1)]
    assert c==c[::-1]
    t0,t1=fmpz_poly([2]),fmpz_poly([0,1]); g=fmpz_poly([c[N]])+c[N+1]*t1
    for k in range(2,N+1): t0,t1=t1,fmpz_poly([0,1])*t1-t0; g+=c[N+k]*t1
    return g
def nonreal(N,p,q):
    r=G(N,p,q).complex_roots(); assert all(m==1 for _,m in r); return sum(1 for x,_ in r if x.imag!=0)
for N,a in ((24,67536),(40,68833),(64,69547),(96,69938)):
    print(N,'non-real zeros in w at a-1e-5: %d, at a+1e-5: %d, on a grid above: %s'%(nonreal(N,a-1,10**5),nonreal(N,a+1,10**5),[nonreal(N,b,1000) for b in range(a//100+2,1000,60)]),flush=True)
