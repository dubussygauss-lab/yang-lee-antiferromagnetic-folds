# Section 11: every collision is a simple fold on the lattices listed below.
# F(a,z)=z^(LN/2) G(a,w), w=z+1/z.  disc_w G is computed exactly over the integers
# (evaluation, interpolation and Chinese remaindering up to a proven bound on the coefficients).
# It is then checked over Q that it has no repeated factor except a, a-1 and a+1.
import sys, time
from collections import defaultdict
from flint import fmpz_poly, fmpz, nmod_poly
def coeffs(L,N):
    S=1<<L; pop=[bin(s).count('1') for s in range(S)]
    v=[sum(((s>>i)^(s>>(i+1)))&1==0 for i in range(L-1)) for s in range(S)]
    tot=defaultdict(int)
    for s0 in range(S):
        st={s0:{(0,0):1}}
        for _ in range(N):
            new={}
            for s,d in st.items():
                for t in range(S):
                    e=L-pop[s^t]+v[t]; q=new.setdefault(t,defaultdict(int))
                    for (A,m),c in d.items(): q[(A+e,m+pop[t])]+=c
            st=new
        for k,c in st[s0].items(): tot[k]+=c
    return tot
def primes():
    p=fmpz(2)**61
    while True:
        p-=1
        while not p.is_probable_prime(): p-=1   # 61-bit: BPSW is a proof below 2^64
        yield int(p)
def run(L,N):
    t0=time.time(); V=L*N; d=V//2; E=(2*L-1)*N
    by=[{} for _ in range(V+1)]
    for (A,m),k in coeffs(L,N).items(): by[m][A]=k
    T=[fmpz_poly([1]),fmpz_poly([0,1])]
    for k in range(2,d+1): T.append(fmpz_poly([0,1])*T[-1]-(2*T[-2] if k==2 else T[-2]))
    n1=sum(sum(by[d+k].values())*sum(abs(int(x)) for x in T[k].coeffs()) for k in range(d+1))
    bound=2*n1**(d-1)*(d*n1)**d            # twice the l1 bound of Res(G,G') as a polynomial in a
    deg=(2*d-1)*E; npt=deg+1
    mod=1; co=[0]*npt; np=0
    for p in primes():
        xs=range(1,npt+1); vals=[]
        for x in xs:
            pw=[1]*(E+1)
            for i in range(1,E+1): pw[i]=pw[i-1]*x%p
            g=[0]*(d+1)
            for k in range(d+1):
                ck=sum(q*pw[A] for A,q in by[d+k].items())%p
                for i in range(k%2,k+1,2): g[i]+=ck*int(T[k][i])
            G=nmod_poly([y%p for y in g],p); D=G.derivative()
            assert G.degree()==d and D.degree()==d-1
            vals.append(int(G.resultant(D)))
        for j in range(1,npt):
            inv=pow(j,-1,p)
            for i in range(npt-1,j-1,-1): vals[i]=(vals[i]-vals[i-1])*inv%p
        P=nmod_poly([vals[-1]],p)
        for i in range(npt-2,-1,-1): P=P*nmod_poly([-(i+1)%p,1],p)+nmod_poly([vals[i]],p)
        c=[int(P[i]) for i in range(npt)]
        inv=pow(mod,-1,p)
        co=[u+mod*((w-u)*inv%p) for u,w in zip(co,c)]; mod*=p; np+=1
        if mod>bound: break
    P=fmpz_poly([u if 2*u<mod else u-mod for u in co])
    mult=[]
    for f,name in ((fmpz_poly([0,1]),'a'),(fmpz_poly([-1,1]),'a-1'),(fmpz_poly([1,1]),'a+1')):
        m=0
        while True:
            q,r=divmod(P,f)
            if r!=0: break
            P=q; m+=1
        mult.append((name,m))
    g=P.gcd(P.derivative())
    print(f'L={L} N={N}: primes {np}, multiplicities {mult}, remaining degree {P.degree()}, repeated part has degree {g.degree()}  [{time.time()-t0:.0f}s]',flush=True)
LIST=[(2,4),(2,6),(2,8),(2,10),(3,4),(3,6),(4,4),(3,8),(5,4),(6,4)]
for L,N in LIST: run(L,N)
