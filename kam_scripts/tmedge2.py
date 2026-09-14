import numpy as np, itertools, pickle, sympy as sp
u=sp.Symbol('u')
def build(L,slope):
    C=list(itertools.product([1,-1],repeat=L)); S=len(C)
    intra=lambda c: sum(1 for j in range(L-1) if c[j]==c[j+1])
    inter=lambda c,d: sum(1 for j in range(L) if c[j]==d[j])
    up=lambda c: sum(1 for x in c if x==1)
    E=np.array([[intra(C[d])+inter(C[c],C[d])+slope*up(C[d]) for d in range(S)] for c in range(S)],dtype=float)
    return C,E,[up(c) for c in C]
def minmean(E):
    S=len(E); P=E.copy(); best=1e18
    for n in range(1,S+1):
        for i in range(S):
            if P[i,i]<1e17: best=min(best,P[i,i]/n)
        P=np.min(P[:,:,None]+E[None,:,:],axis=1)
    return best
def potentials(W):
    S=len(W); h=np.zeros(S)
    for _ in range(4*S):
        h=np.min(W+h[None,:],axis=1)   # h(c) = min_d [ W(c,d) + h(d) ]
    return h
for L,slope in [(2,3),(3,3)]:
    C,E,U=build(L,slope); S=len(C)
    mm=minmean(E); W=E-mm
    h=potentials(W)
    R=W+h[:,None]-h[None,:]
    M=sp.zeros(S,S)
    for c in range(S):
        for d in range(S):
            if abs(R[c,d])<1e-9: M[c,d]=u**U[d]
    print(f"=== L={L}, edge slope {slope}: min-mean={mm}, reduced matrix M(u) ({S}x{S}) ===")
    sp.pprint(M)
    if L==2:
        data=pickle.load(open('edgeL2.pkl','rb'))
        for N in sorted(data)[:5]:
            got=sp.expand((M**N).trace()); want=sum(data[N][m]*u**m for m in range(len(data[N])))
            print(f"   N={N}: tr(M^N)=={sp.Poly(got,u).all_coeffs()[::-1]}   target={data[N]}   match={sp.simplify(got-want)==0}")
    print()
