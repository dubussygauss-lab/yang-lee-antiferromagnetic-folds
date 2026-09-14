import numpy as np, itertools
from krein import Mreal, pieces
np.seterr(all='ignore')
# R[s,s'] = A^{inter} * (A^{row/2} Z^{mag/2})_s (A^{row'/2} Z^{mag'/2})_{s'}
#         = D1 M D1 ,  D1>0 diagonal ,  M[s,s'] = a^{s.s'/2} = e^{u s.s'} , u=(1/2)ln a
# M = (cosh u)^L (x)_i [(1+t)I+(1-t)X_i] , t=tanh u  ->  eigenvalues (2 cosh u)^L t^n , mult C(L,n)
#   t>0 (FM)  : M > 0  -> R > 0 (congruence) -> S R ~ R^{1/2} S R^{1/2} REAL SYMMETRIC -> REAL SPECTRUM
#   t<0 (AF)  : M has sum_{n odd} C(L,n) = 2^{L-1} negative eigenvalues -> R indefinite -> argument fails
def R_of(L,a,x):
    cfg,row=pieces(L); A=np.sqrt(a); Z=np.sqrt(x); n=len(cfg)
    return np.array([[A**(sum(cfg[i][m]*cfg[j][m] for m in range(L))+(row(cfg[i])+row(cfg[j]))/2)
                      *Z**((sum(cfg[i])+sum(cfg[j]))/2) for j in range(n)] for i in range(n)])
print("=== inertia of R : # negative eigenvalues (R is real symmetric) ===")
print("    prediction: 0 for a>1 ;  2^{L-1} for a<1")
for L in [2,3,4,5]:
    pred=2**(L-1)
    out=[]
    for a in [3.0,1.2,0.8,0.3]:
        for x in [0.05,1.0,20.0]:
            ev=np.linalg.eigvalsh((R_of(L,a,x)+R_of(L,a,x).T)/2)
            neg=int(np.sum(ev< -1e-10*max(1,abs(ev).max())))
            out.append((a,neg))
    agg={}
    for a,neg in out: agg.setdefault(a,set()).add(neg)
    print(f"  L={L} (2^(L-1)={pred}): "+"  ".join(f"a={a}: {sorted(s)}" for a,s in agg.items()))
print("\n=== and therefore: is spec(S R) real? ===")
for L in [2,3,4,5]:
    for a in [3.0,1.2,0.8,0.3]:
        nr=[]
        for x in np.geomspace(1e-3,1e3,40):
            ev=np.linalg.eigvals(Mreal(L,a,x))
            nr.append(int(np.sum(np.abs(ev.imag)>1e-9*max(1,np.abs(ev).max()))))
        print(f"  L={L} a={a}: non-real count range {min(nr)}..{max(nr)}   "
              f"({'REAL SPECTRUM everywhere' if max(nr)==0 else 'conjugate pairs occur'})")
