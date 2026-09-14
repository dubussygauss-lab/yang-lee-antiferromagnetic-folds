import numpy as np, itertools, pickle, sympy as sp
u=sp.Symbol('u')
# Ztilde = tr(T^N),  T[c,d] = a^{intra(d)+inter(c,d)} z^{up(d)}.
# Put z = u a^3 (the Newton edge slope for L=2) and extract the leading order in a:
#   exponent e(c,d) = intra(d)+inter(c,d)+3 up(d).   Subtract the min-mean cycle value
#   per step; what survives is a matrix M(u), and the edge polynomial is tr(M(u)^N).
def build(L,slope):
    C=list(itertools.product([1,-1],repeat=L)); S=len(C)
    intra=lambda c: sum(1 for j in range(L-1) if c[j]==c[j+1])
    inter=lambda c,d: sum(1 for j in range(L) if c[j]==d[j])
    up=lambda c: sum(1 for x in c if x==1)
    E=[[intra(C[d])+inter(C[c],C[d])+slope*up(C[d]) for d in range(S)] for c in range(S)]
    return C,E,[up(c) for c in C]
def minmean(E):
    S=len(E); import itertools as it
    best=None
    for n in range(1,S+1):
        # Karp: shortest walks of length n
        d=[[0 if i==j else 10**9 for j in range(S)] for i in range(S)]
        pass
    # brute: simple cycles up to length S
    bestv=10**9
    for n in range(1,S+1):
        D=np.full((S,S),10**9)
        M=np.array(E)
        P=M.copy()
        for _ in range(n-1):
            P=np.min(P[:,:,None]+M[None,:,:],axis=1)
        for i in range(S):
            if P[i,i]<10**8: bestv=min(bestv,P[i,i]/n)
    return bestv
data=pickle.load(open('edgeL2.pkl','rb'))
L=2; slope=3
C,E,U=build(L,slope)
mm=minmean(E); print("min-mean cycle value per step =",mm)
S=len(C)
M=sp.zeros(S,S)
for c in range(S):
    for d in range(S):
        if abs(E[c][d]-mm)<1e-9: M[c,d]=u**U[d]
print("M(u) =")
sp.pprint(M)
print("\n=== check  tr(M(u)^N)  against the computed edge polynomials ===")
for N in sorted(data):
    got=sp.expand((M**N).trace())
    want=sum(data[N][m]*u**m for m in range(len(data[N])))
    print(f"  N={N:2d}: match = {sp.simplify(got-want)==0}   tr(M^N) = {sp.Poly(got,u).all_coeffs()[::-1]}")
