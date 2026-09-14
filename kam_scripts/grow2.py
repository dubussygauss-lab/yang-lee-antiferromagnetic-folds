import numpy as np, itertools, time
from fractions import Fraction
exec(open('grow.py').read().split('print("   L  N')[0].replace('return Ns,nonreal,edges','return Ns,nonreal,edges,best,deg,hull'))
def drop_from_newton(L,N):
    Ns,_,_,best,deg,hull=newton_drop(L,N)
    notneg=0; det=[]
    for k in range(len(hull)-1):
        (m1,c1),(m2,c2)=hull[k],hull[k+1]
        sl=Fraction(c2-c1,m2-m1)
        p=np.zeros(m2-m1+1)
        for m in range(m1,m2+1):
            if m in best and Fraction(best[m])==c1+sl*(m-m1): p[m2-m]=deg[m]
        pp=np.trim_zeros(p,'f')
        r=np.roots(pp) if len(pp)>1 else np.array([])
        bad=int(np.sum(~((np.abs(r.imag)<1e-9*np.maximum(np.abs(r),1)) & (r.real<0))))
        notneg+=bad; det.append((m2-m1,len(r),bad))
    return Ns,notneg,det
print("  L  N   Ns  Newton 'not real-negative'   (cross-check: drop from exist3)")
ref={(2,3):0,(2,4):4,(2,5):4,(2,6):4,(2,7):4,(3,3):0,(3,4):4,(3,5):4,(4,3):0,(4,4):12}
for (L,N) in [(2,3),(2,4),(2,5),(2,6),(2,7),(2,8),(2,9),(3,3),(3,4),(3,5),(3,6),(4,3),(4,4),(4,5),(5,4)]:
    if L*N>20: continue
    Ns,bad,det=drop_from_newton(L,N)
    tag=f"   ref={ref[(L,N)]}  {'OK' if ref[(L,N)]==bad else '*** MISMATCH ***'}" if (L,N) in ref else ""
    print(f"  {L}  {N}  {Ns:3d}          {bad:3d}            edges(len,deg,bad)="
          +",".join(f"({d[0]},{d[1]},{d[2]})" for d in det)+tag,flush=True)
