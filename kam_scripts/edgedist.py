import numpy as np, time
from dp import cm_Nm2
print("=== L=2 ladder: edge polynomial coefficients N(m), m=0..N   (c_m = 3|m-N| exactly) ===")
data={}
for N in range(4,21,2):
    t0=time.time(); c,Nn=cm_Nm2(2,N)
    assert all(int(c[m])==3*abs(m-N) for m in range(2*N+1)), "c_m not 3|m-N|"
    co=[int(Nn[m]) for m in range(0,N+1)]     # left edge, m=0..N
    data[N]=co
    print(f"  N={N:2d}: {co}   [{time.time()-t0:.1f}s]",flush=True)
print("\n  ratios N(m)/N(m-1) for N=20:", [round(data[20][i]/data[20][i-1],4) for i in range(1,21)])
print("\n=== roots of the edge polynomial, complex-plane structure ===")
print("   N   deg  #non-real  frac      |root| range (real ones)      complex roots: |z|, arg/pi")
for N in sorted(data):
    p=np.array(data[N][::-1],dtype=float)     # highest power first
    r=np.roots(p)
    re=r[np.abs(r.imag)<1e-9*np.maximum(np.abs(r),1)]
    cx=r[np.abs(r.imag)>=1e-9*np.maximum(np.abs(r),1)]
    s=", ".join(f"{abs(x):.4f}@{np.angle(x)/np.pi:+.3f}" for x in sorted(cx,key=lambda w:-w.imag)[:4])
    print(f"  {N:3d}  {len(r):3d}    {len(cx):3d}   {len(cx)/len(r):.3f}   "
          f"[{abs(re).min():.4g},{abs(re).max():.4g}]   {s}")
np.save('edge_L2.npy',np.array([0]))
import pickle; pickle.dump(data,open('edgeL2.pkl','wb'))
