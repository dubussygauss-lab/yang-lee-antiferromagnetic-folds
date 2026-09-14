import numpy as np
from fast2 import prep, top3
from run import sector_top, solveT
np.seterr(all='ignore')

def allsec(L,a,z,lat='square'):
    data,row,mag=prep(L,lat); A=complex(a); Z=complex(z)
    pref=A**(row/4.)*Z**(mag/4.); rec=[]
    for d in data:
        IDX=d['IDX']; PH=d['PH']*d['MASK']
        W=A**(d['INT']/2.)*pref[d['IR']][:,None,None]*pref[IDX][None,:,:]
        M=(W*PH[None,:,:]).sum(axis=2)*np.sqrt(np.outer(d['P'],1.0/d['P'])).T
        for v in np.abs(np.linalg.eigvals(M)): rec.append((v,d['k']))
    rec.sort(reverse=True); return rec

print("=== are the solutions found by the k={0,L/2} solver GENUINELY dominant? ===")
cases=[(4,0.30,-1.420205e-02+1.422628e-03j),
       (6,0.30,-2.03974e+01+2.73648e+01j),
       (6,0.30,-1.256764e-02-3.061109e-03j),
       (8,0.30,-4.28787e+00-2.76157e+01j),
       (10,0.30, 3.93188e+00+2.48720e+01j)]
for L,a,z in cases:
    r=allsec(L,a,z); v=[x[0] for x in r]; k=[x[1] for x in r]
    eq = sum(1 for x in v[:6] if abs(x/v[0]-1)<1e-8)
    print(f"  L={L:2d} z={z:.5e}:  top6 |lam|/|lam1| = "
          +", ".join(f"{x/v[0]:.8f}" for x in v[:6]))
    print(f"           momenta k = {k[:6]}   (L/2={L//2})   #equimodular at top = {eq}")
