# Section 9: no collisions at or above T* for two chains.
# (1) the identities used in the proof, symbolically; (2) certified root isolation (Arb) for many N.
import sympy as sp
a,t,l=sp.symbols('a t lambda',positive=True); z=-t
C=l**3-(a**3*(1+z**2)+(1+a**2)*z)*l**2-a**2*(1-a**2)*z*((1+a**2)*z+a*(1+z**2))*l+a**2*(1-a**2)**3*z**3
m=(1-a**2)*t; g=a**3*t**2-(1-a**4)*t+a**3
chk=lambda e:sp.simplify(e)==0
print('C(-m)   :',chk(C.subs(l,-m)-2*a**2*(1-a**2)**2*t**2*(t-a)*(1-a*t)))
print('C(0)    :',chk(C.subs(l,0)+a**2*(1-a**2)**3*t**3))
print('C(m)    :',chk(C.subs(l,m)-2*(1-a**2)**3*t**3))
print('C(a^2 m):',chk(C.subs(l,a**2*m)-a**2*(1-a**2)**3*t**2*g))
print('g(1/a)  :',chk(g.subs(t,1/a)-(2*a**2-1)*(a**2+1)/a),' g\'(1/a):',chk(sp.diff(g,t).subs(t,1/a)-(a**4+2*a**2-1)))
from flint import fmpz_poly
def G(N,p,q):
    S=[(0,0),(0,1),(1,0),(1,1)]
    T=[[fmpz_poly([0]*(v[0]+v[1])+[p**k*q**(3-k)]) for v in S for k in [int(v[0]==v[1])+int(s[0]==v[0])+int(s[1]==v[1])]] for s in S]
    mul=lambda A,B:[[sum((A[i][k]*B[k][j] for k in range(4)),fmpz_poly([0])) for j in range(4)] for i in range(4)]
    R=None;B=T;n=N
    while n:
        if n&1: R=B if R is None else mul(R,B)
        n>>=1
        if n: B=mul(B,B)
    F=sum((R[i][i] for i in range(4)),fmpz_poly([0])); c=[F[i] for i in range(2*N+1)]
    t0,t1=fmpz_poly([2]),fmpz_poly([0,1]); g=fmpz_poly([c[N]])+c[N+1]*t1
    for k in range(2,N+1): t0,t1=t1,fmpz_poly([0,1])*t1-t0; g+=c[N+k]*t1
    return g
def nonreal(N,p,q):
    r=G(N,p,q).complex_roots(); assert all(mm==1 for _,mm in r); return sum(1 for x,_ in r if x.imag!=0)
for p,q in ((70711,100000),(7072,10000),(72,100),(8,10),(9,10),(97,100)):
    print('a=%g'%(p/q),'non-real zeros for N=4..64:',sorted(set(nonreal(N,p,q) for N in range(4,66,2))),flush=True)
for p,q in ((7070,10000),(70,100),(69,100)):
    print('a=%g'%(p/q),'non-real zeros for N=40,80,120,160:',[nonreal(N,p,q) for N in (40,80,120,160)],flush=True)
