import itertools, numpy as np, sympy as sp
u=sp.Symbol('u')
def states(w): return [s for s in range(1<<w) if (s&(s<<1))==0]
def indep(w,N):
    st=states(w); n=len(st); M=sp.zeros(n,n)
    for i,s in enumerate(st):
        for j,t in enumerate(st):
            if not (s&t): M[i,j]=u**bin(t).count('1')
    return sp.Poly(sp.expand((M**N).trace()),u)
print("=== Theorem 1: verify the three counts and the Newton failure ===")
print("  m  N   alpha  a_alpha  a_{a-1}  (=2alpha?)  a_{a-2}  bound alpha(alpha-1)  Newton k=a-1 holds?")
for m in [2,3,4,5]:
    for N in [4,6,8]:
        if m*N>40: continue
        P=indep(m,N); al=P.degree(); c=[int(P.coeff_monomial(u**k)) for k in range(al+1)]
        alpha=m*N//2
        aa,a1,a2=c[al],c[al-1],c[al-2]
        bd=alpha*(alpha-1)
        # Newton at k=al-1, n=al :  a_{k}^2 >= a_{k-1} a_{k+1} (1+1/k)(1+1/(n-k))
        lhs=a1*a1; rhs=a2*aa*(1+sp.Rational(1,al-1))*(1+sp.Rational(1,1))
        print(f"  {m}  {N}   {al:3d}({alpha})   {aa:4d}   {a1:6d} ({'OK' if a1==2*alpha else '***'})"
              f"    {a2:6d}   {bd:6d}         {'holds' if lhs>=rhs else 'FAILS'}")
print("\n=== independent check: are all size-(alpha-1) independent sets inside a colour class? ===")
def brute(w,N):
    V=[(i,j) for i in range(N) for j in range(w)]
    def nb(v):
        i,j=v; o=[((i+1)%N,j),((i-1)%N,j)]
        if j+1<w: o.append((i,j+1))
        if j-1>=0: o.append((i,j-1))
        return o
    alpha=w*N//2
    X={v for v in V if (v[0]+v[1])%2==0}; Y=set(V)-X
    bad=0; tot=0
    for S in itertools.combinations(V,alpha-1):
        Ss=set(S)
        if any(n in Ss for v in S for n in nb(v)): continue
        tot+=1
        if not (Ss<=X or Ss<=Y): bad+=1
    return tot,bad,alpha
for w,N in [(2,4),(3,4),(2,6)]:
    tot,bad,alpha=brute(w,N)
    print(f"  w={w} N={N}: #size-(alpha-1) independent sets = {tot} (2alpha={2*alpha}), "
          f"outside both classes: {bad}   {'Lemma 2 OK' if bad==0 and tot==2*alpha else '***'}")
