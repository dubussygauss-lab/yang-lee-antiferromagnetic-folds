import numpy as np
from krein import Tc, Mreal
np.seterr(all='ignore')
print("=== robust similarity check: compare sorted MODULI (phase-blind) ===")
for L in [2,3,4,5]:
    ok=True
    for a,x in [(0.5,3.7),(2.0,0.31),(0.3,0.02),(1.5,55.0),(0.8,1.0)]:
        m1=np.sort(np.abs(np.linalg.eigvals(Tc(L,a,-x))))
        m2=np.sort(np.abs(np.linalg.eigvals(Mreal(L,a,x))))
        ok &= np.allclose(m1,m2,rtol=1e-8)
    print(f"  L={L}: |spec(T)| == |spec(SR)| in all tests: {ok}")

print("\n=== robust EP counter: changes in the number of NON-REAL eigenvalues ===")
def nc(L,a,x,tol=1e-8):
    ev=np.linalg.eigvals(Mreal(L,a,x))
    sc=max(np.abs(ev).max(),1e-300)
    return int(np.sum(np.abs(ev.imag)>tol*sc))
def eps(L,a,N=4000,lo=1e-4,hi=1e4):
    xs=np.geomspace(lo,hi,N); c=np.array([nc(L,a,x) for x in xs])
    return int(np.sum(np.diff(c)!=0)), int(c.max())
print("   L    a      regime   #EP (count changes)   max non-real")
for L in [2,3,4,5]:
    for a in [3.0,1.5,1.05,0.95,0.7,0.5,0.3,0.15]:
        e,mx=eps(L,a)
        print(f"   {L}  {a:5.2f}   {'FM' if a>1 else 'AF'}        {e:4d}                {mx}")
    print()
