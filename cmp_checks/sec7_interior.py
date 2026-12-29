# short route: for L>=4 the zeros of F(a,.) on the scale a^4 converge to the zeros of the lattice gas on the interior chains
import numpy as np, itertools, mpmath as mp
mp.mp.dps=60
def poly(L,N):
    from collections import defaultdict
    S=1<<L; pop=[bin(s).count('1') for s in range(S)]; v=[sum(((s>>i)^(s>>(i+1)))&1==0 for i in range(L-1)) for s in range(S)]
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
def gas(N,M):
    sites=[(r,j) for r in range(M) for j in range(N)]; c=[0]*(N*M+1)
    for s in itertools.product((0,1),repeat=N*M):
        d=dict(zip(sites,s))
        if any(d[(r,j)] and d[(r,(j+1)%N)] for r in range(M) for j in range(N)) or any(d[(r,j)] and d[(r+1,j)] for r in range(M-1) for j in range(N)): continue
        c[sum(s)]+=1
    while c[-1]==0: c.pop()
    return c
for L,N in ((4,4),(5,4),(4,6)):
    c=gas(N,L-2); r=np.roots(c[::-1]); nr=sorted([x for x in r if abs(x.imag)>1e-9],key=lambda x:-abs(x.imag))[:2]
    tot=poly(L,N); E=(2*L-1)*N; a=mp.mpf('1e-3')
    co=[sum(mp.mpf(k)*a**(A-E+4*m) for (A,m),k in tot.items() if m==mm) for mm in range(L*N+1)]
    z=mp.polyroots(co[::-1],maxsteps=400,extraprec=400); y=sorted(z,key=lambda x:abs(x-complex(nr[0])))[0]
    print(f'L={L} N={N}: lattice gas on {L-2} chains has {sum(abs(x.imag)>1e-9 for x in r)} non-real zeros of {len(r)}; one of them {nr[0]:.5f}; nearest zero of F(a,a^4 y) at a=1e-3: {complex(y):.5f}')
