import sympy as sp, numpy as np, pickle, time
ax,ay,z=sp.symbols('a_x a_y z')
def core_disc(F):
    D=sp.factor(sp.resultant(F,sp.diff(F,z),z)); c=1
    for f,e in sp.factor_list(D)[1]:
        f=sp.expand(f)
        if f in (ax,ay,ax-1,ax+1,ay-1,ay+1) or not (f.has(ax) or f.has(ay)): continue
        c*=f
    return sp.expand(c)
F=sp.sympify(pickle.load(open('Faniso_2_4.pkl','rb')))
t0=time.time(); C=core_disc(F)
print(f"L=2 N=4: core discriminant deg=({sp.degree(C,ax)},{sp.degree(C,ay)})  [{time.time()-t0:.0f}s]")
g=sp.lambdify((ax,ay),C,'numpy')
print("\n=== does the fold curve pass through the isotropic point a_x=a_y=0.4627553? ===")
print("   Delta(0.4627553,0.4627553) =", float(g(0.4627553,0.4627553)))
print("   (scale: Delta(0.5,0.5) =", float(g(0.5,0.5)),")")
print("\n=== trace the curve: for each a_x, solve Delta(a_x,.)=0 for real a_y in (0,1) ===")
P=sp.Poly(C,ay); co=[sp.lambdify(ax,c,'numpy') for c in P.all_coeffs()]
print("    a_x      real roots a_y in (0,1)")
for X in [0.05,0.1,0.2,0.3,0.4,0.4627553,0.5,0.6,0.7,0.8,0.9,0.95,0.99]:
    c=np.array([float(f(X)) for f in co])
    r=np.roots(np.trim_zeros(c,'f'))
    good=sorted(x.real for x in r if abs(x.imag)<1e-8*max(abs(x),1) and 0<x.real<1)
    print(f"   {X:8.5f}   {[round(v,6) for v in good]}")
print("\n=== FM quadrant a_x,a_y>1 ===")
for X in [1.05,1.3,2.0,4.0,10.0]:
    c=np.array([float(f(X)) for f in co])
    r=np.roots(np.trim_zeros(c,'f'))
    good=sorted(x.real for x in r if abs(x.imag)<1e-8*max(abs(x),1) and x.real>1)
    print(f"   a_x={X:6.2f}   a_y>1 roots: {[round(v,6) for v in good] if good else 'none'}")
