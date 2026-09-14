import sympy as sp, numpy as np, pickle
from scipy.optimize import fsolve
ax,ay,z=sp.symbols('a_x a_y z')
F=sp.sympify(pickle.load(open('Faniso_2_4.pkl','rb')))
Fz=sp.diff(F,z); Fzz=sp.diff(F,z,2)
f=sp.lambdify((ax,ay,z),F,'numpy'); fz=sp.lambdify((ax,ay,z),Fz,'numpy'); fzz=sp.lambdify((ax,ay,z),Fzz,'numpy')
def sysR(v):
    A=v[0]+1j*v[1]; B=v[2]+1j*v[3]; Z=v[4]+1j*v[5]
    r=[f(A,B,Z),fz(A,B,Z),fzz(A,B,Z)]
    out=[]
    for x in r: out+= [x.real,x.imag]
    return out
print("=== A2 (cusp) points of the projection: F=F_z=F_zz=0 in COMPLEX (ax,ay,z) ===")
rng=np.random.default_rng(1); sols=[]
for _ in range(4000):
    v0=rng.uniform(-1.5,1.5,6)
    s,info,ier,msg=fsolve(sysR,v0,full_output=True,xtol=1e-13)
    if ier!=1: continue
    r=np.array(sysR(s)); 
    if np.max(np.abs(r))>1e-9: continue
    A=s[0]+1j*s[1]; B=s[2]+1j*s[3]; Z=s[4]+1j*s[5]
    if abs(A)<1e-6 or abs(B)<1e-6 or abs(Z)<1e-9: continue
    if not any(abs(A-p[0])+abs(B-p[1])+abs(Z-p[2])<1e-6 for p in sols): sols.append((A,B,Z))
print(f"   found {len(sols)} distinct cusp points")
real=[p for p in sols if abs(p[0].imag)<1e-8 and abs(p[1].imag)<1e-8]
print(f"   of which with REAL (a_x,a_y): {len(real)}")
for p in real[:12]:
    print(f"      a_x={p[0].real:+.6f}  a_y={p[1].real:+.6f}  z={p[2]:.6f}")
phys=[p for p in real if p[0].real>0 and p[1].real>0]
print(f"   with a_x,a_y > 0 (physical couplings): {len(phys)}")
for p in phys: print(f"      a_x={p[0].real:.6f} a_y={p[1].real:.6f} z={p[2]:.6f}  "
                     f"({'AF' if p[0].real<1 and p[1].real<1 else 'mixed/FM'})")
