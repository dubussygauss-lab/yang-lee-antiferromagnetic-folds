# independent small checks of every counting/inequality step used in the hand proof
from itertools import combinations
from collections import Counter
from math import comb
import sympy as sp
def gaps(x,N):
    p=[i for i in range(N) if x>>i&1]
    return [((p[(i+1)%len(p)]-p[i]-1)%N)+1 for i in range(len(p))]
rot=lambda x,N:((x<<1)|(x>>(N-1)))&((1<<N)-1)
ed=lambda x,N:bin(x&rot(x,N)).count('1')
pc=lambda x:bin(x).count('1')
# 1 coupling lemma: n-|t|+e(t)+|s&t| >= w(s)/2
for N in (4,6,8,10):
    n=N//2;S=1<<N;w=[sum(g%2 for g in gaps(x,N)) if x else 0 for x in range(S)];c=[n-pc(x)+ed(x,N) for x in range(S)]
    print("coupling lemma N",N,all(2*(c[t]+pc(s&t))>=w[s] for s in range(S) for t in range(S)))
# 2 order of B(X): eps=s a^th ; check exponent>=th*chi for th in {1/6,1/4,1/3,1/2,1}: monomials a^i eps^k, order i+th k
def B(X,N):
    P=Counter()
    for Y in range(1<<N):
        i=2*ed(Y,N)+2*pc(X&Y);m=pc(Y)
        for k in range(m+1):P[i,k]+=comb(m,k)*(-1)**(m-k)
    return {k:v for k,v in P.items() if v}
from fractions import Fraction as Fr
for N in (4,6,8):
    ok=True
    for X in range(1,1<<N):
        b=B(X,N);chi=sum(g%3==2 for g in gaps(X,N))
        for th in (Fr(1,6),Fr(1,4),Fr(1,3),Fr(1,2),Fr(1)):
            ok&=min(i+th*k for i,k in b)>=th*chi
    print("boundary order lemma N",N,ok)
# 3 L=4 remainder counts
for m in (1,2,3):
    N=6*m+2;r=[]
    sets=[x for x in range(1<<N)] if N<=14 else None
    def gen(ms):
        out=set()
        from sympy.utilities.iterables import multiset_permutations
        for q in multiset_permutations(ms):
            for st in range(N):
                x=0;p=st
                for g in q: x|=1<<(p%N);p+=g
                out.add(x)
        return out
    P=gen([2]+[3]*(2*m));Q=gen([4,4]+[3]*(2*m-2))
    M1=sum(not a&b for a in P for b in P);M2=2*sum(not a&b for a in P for b in Q);M3=sum(not a&b for a in Q for b in Q)
    print("m",m,(M1,M2,M3)==(N*(2*m+1),2*N*(2*m-1),N*(2*m-1)*(2*m*m+13*m-6)//6),(M1,M2,M3))
# 4 leading coefficients of the hard-square polynomial on the interior chains (Proposition 7.2)
import networkx as nx
def top(G):
    V=list(G);id={v:i for i,v in enumerate(V)};nb=[sum(1<<id[y] for y in G[x]) for x in V]
    from functools import lru_cache
    @lru_cache(None)
    def f(mask):
        if not mask:return (1,)
        v=max((i for i in range(len(V)) if mask>>i&1),key=lambda i:pc(nb[i]&mask)) if False else (mask&-mask).bit_length()-1
        a=f(mask&~(1<<v));b=f(mask&~(1<<v)&~nb[v]);r=[0]*max(len(a),len(b)+1)
        for i,x in enumerate(a):r[i]+=x
        for i,x in enumerate(b):r[i+1]+=x
        return tuple(r)
    return f((1<<len(V))-1)
for M,N in ((2,4),(2,6),(3,4),(3,6),(4,4),(4,6)):
    p=top(nx.cartesian_product(nx.path_graph(M),nx.cycle_graph(N)));al=len(p)-1
    print("cylinder",M,N,p[-1]==2,p[-2]==2*al,p[-3]>al*(al-1))
# 5 the constant C of Lemma A.5 from the kernel K'' against the values in Remark A.6, n=3,5
for N in (6,10):
    n=N//2;A=sum(1<<i for i in range(0,N,2));Bc=A<<1
    ty=lambda g:Counter(g)
    U=[x for x in range(1,1<<N) if ed(x,N)==0 and pc(x)==n-1]
    E=[x for x in range(1,1<<N) if ed(x,N)==0 and ty(gaps(x,N))==Counter({3:2,**({4:(n-3)//2} if n>3 else {})})]
    Ks=lambda x,y:int(not x&y)-int(not x&A and not y&Bc)-int(not x&Bc and not y&A)
    f={y:sum(Ks(x,y) for x in E) for y in U};res=[]
    for L in range(6,11):
        f={y:sum(f[x]*Ks(x,y) for x in U) for y in U}   # rows 3..L-2
        res.append(sum(f[x]*Ks(x,y) for x in U for y in E))
    print("C, N",N,res)
