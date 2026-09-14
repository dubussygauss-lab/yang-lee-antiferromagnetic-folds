import sympy as sp, numpy as np, pickle
from scipy.optimize import fsolve
ax,ay,z=sp.symbols('a_x a_y z')
F=sp.sympify(pickle.load(open('Faniso_2_4.pkl','rb')))
f=sp.lambdify((ax,ay,z),F,'numpy'); fz=sp.lambdify((ax,ay,z),sp.diff(F,z),'numpy')
fzz=sp.lambdify((ax,ay,z),sp.diff(F,z,2),'numpy')
def sysR(v):
    A=v[0]+1j*v[1]; B=v[2]+1j*v[3]; Z=v[4]+1j*v[5]
    out=[]
    for x in [f(A,B,Z),fz(A,B,Z),fzz(A,B,Z)]: out+=[x.real,x.imag]
    return out
rng=np.random.default_rng(7); sols=[]
for _ in range(6000):
    s,info,ier,msg=fsolve(sysR,rng.uniform(-1.5,1.5,6),full_output=True,xtol=1e-14)
    if ier!=1: continue
    r=np.max(np.abs(sysR(s)))
    A=s[0]+1j*s[1]; B=s[2]+1j*s[3]; Z=s[4]+1j*s[5]
    if r>1e-10 or abs(A)<1e-5 or abs(B)<1e-5 or abs(Z)<1e-8: continue
    # normalise scale for dedup
    if not any(abs(A-p[0])<1e-5 and abs(B-p[1])<1e-5 and abs(Z-p[2])<1e-5 for p in sols):
        sols.append((A,B,Z))
print(f"raw distinct solutions: {len(sols)}")
print("\n  a_x                a_y                 z                    |resid|")
for A,B,Z in sorted(sols,key=lambda p:(round(abs(p[0]),4),round(p[0].real,4))):
    rr=max(abs(x) for x in [f(A,B,Z),fz(A,B,Z),fzz(A,B,Z)])
    print(f"  {A:.5f}  {B:.5f}  {Z:.5f}   {rr:.1e}")
print("\n=== Fable's eight (its a_x = my a_y): (+-0.4476+-0.6266i, +-0.5696-+0.4389i) ===")
tgt=[(0.4476+0.6266j),(0.4476-0.6266j),(-0.4476+0.6266j),(-0.4476-0.6266j)]
for A,B,Z in sols:
    m=[abs(B-t)<2e-3 for t in tgt]   # compare MY a_y to its a_x
    if any(m): print(f"   match: a_y={B:.5f} (its a_x)  with a_x={A:.5f} (its a_y)")
