import numpy as np, itertools, pickle, sympy as sp
u=sp.Symbol('u')
def build(L,slope):
    C=list(itertools.product([1,-1],repeat=L)); S=len(C)
    intra=lambda c: sum(1 for j in range(L-1) if c[j]==c[j+1])
    inter=lambda c,d: sum(1 for j in range(L) if c[j]==d[j])
    up=lambda c: sum(1 for x in c if x==1)
    E=np.array([[intra(C[d])+inter(C[c],C[d])+slope*up(C[d]) for d in range(S)] for c in range(S)],dtype=float)
    return C,E,[up(c) for c in C]
L,slope=2,3
C,E,U=build(L,slope); S=len(C); W=E-3.0
print("reduced weights W (rows=from, cols=to):\n",W.astype(int))
# value iteration with period handling: h_k(c) = min over length-k paths
h=np.zeros(S); hist=[]
for k in range(400):
    h=np.min(W+h[None,:],axis=1); h-=h.min(); hist.append(h.copy())
# check for a 2-cycle in the iteration
print("last four h:", [list(np.round(x,3)) for x in hist[-4:]])
for hh in {tuple(np.round(x,6)) for x in hist[-8:]}:
    hh=np.array(hh); R=W+hh[:,None]-hh[None,:]
    if R.min()<-1e-9: continue
    M=sp.zeros(S,S)
    for c in range(S):
        for d in range(S):
            if abs(R[c,d])<1e-9: M[c,d]=u**U[d]
    data=pickle.load(open('edgeL2.pkl','rb'))
    ok=all(sp.simplify(sp.expand((M**N).trace())-sum(data[N][m]*u**m for m in range(len(data[N]))))==0
           for N in sorted(data)[:4])
    print(f"\n candidate potential h={list(hh)}  ->  R>=0, matches edge polys: {ok}")
    sp.pprint(M)
    if ok:
        print("\n char poly of M(u):", sp.factor(sp.expand(M.charpoly(sp.Symbol('lam')).as_expr())))
        break
