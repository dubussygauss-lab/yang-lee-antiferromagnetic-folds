import sympy as sp, numpy as np, pickle, time
ax,ay,z=sp.symbols('a_x a_y z')
F=sp.sympify(pickle.load(open('Faniso_2_4.pkl','rb')))
t0=time.time()
D=sp.factor(sp.resultant(F,sp.diff(F,z),z))
core=1
for f,e in sp.factor_list(D)[1]:
    f=sp.expand(f)
    if f in (ax,ay,ax-1,ax+1,ay-1,ay+1) or not (f.has(ax) or f.has(ay)): continue
    core*=f
print(f"=== L=2 N=4 : core discriminant, deg=({sp.degree(core,ax)},{sp.degree(core,ay)}) [{time.time()-t0:.0f}s]")
g=sp.lambdify((ax,ay),core,'numpy')
print("\n=== real points of Delta=0 in the two quadrants (sign changes on a grid) ===")
for name,rng in [("AF  (0<a<1)",np.linspace(0.02,0.99,320)),("FM  (a>1)",np.geomspace(1.01,60,320))]:
    X,Y=np.meshgrid(rng,rng); V=g(X,Y)
    s=np.sign(V); has=(np.any(np.diff(s,axis=0)!=0) or np.any(np.diff(s,axis=1)!=0))
    print(f"   {name}: Delta changes sign -> real fold curve present? {has}")
print("\n=== isotropic slice ax=ay=a : real roots (cross-check with earlier run) ===")
iso=sp.factor(sp.expand(core.subs(ay,ax)))
rr=[]
for f,e in sp.factor_list(iso)[1]:
    f=sp.expand(f)
    if not f.has(ax): continue
    rr+=[float(sp.N(r,12)) for r in sp.Poly(f,ax).real_roots()]
print("   real roots:",sorted(set(round(x,8) for x in rr)))
print("   (earlier isotropic run gave a*=0.4627553 ; note a here is a=e^{2K} vs a_x=a^{1/2}? check)")
print("\n=== CUSPS: singular points of Delta in the real AF quadrant ===")
Dx=sp.diff(core,ax); Dy=sp.diff(core,ay)
gx=sp.lambdify((ax,ay),Dx,'numpy'); gy=sp.lambdify((ax,ay),Dy,'numpy')
from scipy.optimize import fsolve
found=[]
for x0 in np.linspace(0.05,0.95,14):
    for y0 in np.linspace(0.05,0.95,14):
        sol,info,ier,msg=fsolve(lambda v:[float(g(*v)),float(gx(*v)),float(gy(*v))][:2],[x0,y0],full_output=True)
        r=abs(g(*sol))+abs(gx(*sol))+abs(gy(*sol))
        if ier==1 and r<1e-8 and 0<sol[0]<1 and 0<sol[1]<1:
            if not any(abs(sol[0]-p[0])+abs(sol[1]-p[1])<1e-6 for p in found): found.append(tuple(sol))
print("   candidate cusps in AF quadrant:",[(round(p[0],6),round(p[1],6)) for p in found] or "none")
