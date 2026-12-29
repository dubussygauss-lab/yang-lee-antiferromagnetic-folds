# Check of the definition of the threshold T*(L) in Remark 9.9: just below the listed value of a
# the dominant eigenvalue of T(a,-e^u), taken with non-negative imaginary part, jumps at some u>0,
# and just above it there is no jump.  Each jump is printed as (u, phase before, phase after).
import numpy as np
from sec11_scan import build, jumps, TH
us=np.concatenate([np.linspace(1e-3,1.5,220),np.linspace(1.52,8,60)])
ok=True
for L in (2,3,4,5,6):
    P=build(L)
    for d in (-1e-2,-1e-3,1e-4,1e-3):
        j=jumps(P,L,TH[L]+d,us)
        nonreal=[x for x in j if min(abs(x[1]),abs(x[1]-np.pi))>1e-2 or min(abs(x[2]),abs(x[2]-np.pi))>1e-2]
        good=(len(j)>0) if d<0 else (len(j)==0)
        ok&=good
        print(f'L={L} a=a_L{d:+.0e}',j,'OK' if good else 'FAIL',flush=True)
print('ALL OK' if ok else 'FAILED')
