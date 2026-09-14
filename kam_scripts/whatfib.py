import numpy as np
from big import build_M, tables
print("=== which column configurations survive?  (slope 4) ===")
for L in range(3,9):
    n,ent,upk,mm=build_M(L,4,verbose=False)
    idx,up,intra=tables(L)
    # recover the kept state indices
    S=1<<L
    # rebuild keep list the same way build_M did, by re-deriving from ent is not possible;
    # instead: brute force small L to list surviving columns
    print(f"  L={L}: states={n}   (F_L = {[1,1,2,3,5,8,13,21,34,55][L]})")
print("\n=== list the surviving columns explicitly for small L ===")
import itertools
from edgeTM2 import pieces, karp_minmean
from fractions import Fraction
def survivors(L,slope):
    C,intra,up,inter=pieces(L); S=len(C)
    E=(intra[None,:]+inter+slope*up[None,:]).astype(float)
    mm=float(Fraction(karp_minmean(E)).limit_denominator(64))
    W=E-mm; h=np.zeros(S)
    for _ in range(3000): h=np.min(W+h[None,:],axis=1); h-=h.min()
    R=W+h[None,:]-h[:,None]; Z=np.abs(R)<1e-8
    keep=np.arange(S)
    while True:
        sub=Z[np.ix_(keep,keep)]; k2=keep[sub.any(1)&sub.any(0)]
        if len(k2)==len(keep): break
        keep=k2
    return [''.join('+' if x==1 else '-' for x in C[k]) for k in keep]
for L in [3,4,5,6]:
    s=survivors(L,4)
    print(f"  L={L} ({len(s)} states): {s}")
