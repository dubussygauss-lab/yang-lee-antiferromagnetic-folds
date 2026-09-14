import numpy as np, itertools
from fractions import Fraction
from edgeTM2 import pieces, karp_minmean
print("=== check the closed forms:  min-mean = 3L/2 (slope 3),  2L-1 (slope 4) ===")
for L in range(2,10):
    C,intra,up,inter=pieces(L)
    for s in (3,4):
        E=(intra[None,:]+inter+s*up[None,:]).astype(float)
        mm=Fraction(karp_minmean(E)).limit_denominator(64)
        pred=Fraction(3*L,2) if s==3 else Fraction(2*L-1)
        print(f"  L={L} slope={s}: min-mean={mm}  predicted={pred}  {'OK' if mm==pred else '***'}",flush=True)
