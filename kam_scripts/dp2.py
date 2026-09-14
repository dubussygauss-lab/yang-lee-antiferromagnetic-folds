import numpy as np, time
from fractions import Fraction
from dp import cm_Nm2
def hull_edges(c,Nn):
    pts=[(m,int(c[m])) for m in range(len(c)) if c[m]<10**8]
    h=[]
    for p in pts:
        while len(h)>=2 and (h[-1][1]-h[-2][1])*(p[0]-h[-1][0])>=(p[1]-h[-1][1])*(h[-1][0]-h[-2][0]): h.pop()
        h.append(p)
    out=[]
    for k in range(len(h)-1):
        (m1,c1),(m2,c2)=h[k],h[k+1]; sl=Fraction(c2-c1,m2-m1)
        co=np.zeros(m2-m1+1)
        for m in range(m1,m2+1):
            if Fraction(int(c[m]))==c1+sl*(m-m1): co[m2-m]=float(Nn[m])
        p=np.trim_zeros(co,'f')
        r=np.roots(p) if len(p)>1 else np.array([])
        bad=int(np.sum(~((np.abs(r.imag)<1e-9*np.maximum(np.abs(r),1))&(r.real<0))))
        out.append((m1,m2,int(sl.numerator) if sl.denominator==1 else float(sl),len(r),bad))
    return h,out
print("  L  N   c_min  hull-edge (len,#roots,#not-real-neg)                total 'bad'")
for L in [2,3,4]:
    for N in range(3,15 if L==2 else 11):
        if L*N>60: break
        t0=time.time(); c,Nn=cm_Nm2(L,N)
        h,ed=hull_edges(c,Nn)
        tot=sum(e[4] for e in ed)
        print(f"  {L} {N:2d}   {int(min(c)):3d}   "+" ".join(f"({e[1]-e[0]},{e[3]},{e[4]})" for e in ed)
              +f"        {tot}   [{time.time()-t0:.0f}s]",flush=True)
    print()
