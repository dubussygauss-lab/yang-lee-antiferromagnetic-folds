import numpy as np, sympy as sp
a,z,lam=sp.symbols('a z lambda')
H=sp.Matrix([[a**2, sp.sqrt(2)*a, 1],[sp.sqrt(2)*a, a**2+1, sp.sqrt(2)*a],[1, sp.sqrt(2)*a, a**2]])
T=sp.expand(sp.diag(a,z,a*z**2)*H)
f=sp.lambdify((a,z),T,'numpy')
astar=float([r for r in sp.Poly(a**4+2*a**3-1,a).real_roots() if 0<sp.N(r)<1][0].evalf(20))
print(f"endpoint a* = {astar:.12f}")
print("\n  a        z(branch)     |lam_c|     lam_R      lam_3     |lam_3|/lam_R   arg lam_c/pi")
for av in [0.3,0.5,0.65,0.70,0.71,0.715,0.7166,astar-1e-6,astar]:
    d=(1-av**4)**2-4*av**6
    if d<0: print(f"  {av:.6f}: past the endpoint"); continue
    zv=(-(1-av**4)-np.sqrt(d))/(2*av**3)
    ev=np.linalg.eigvals(np.array(f(av,zv),dtype=float))
    lamR=zv*(av**2-1)
    cx=[e for e in ev if abs(e.imag)>1e-9]; re=[e.real for e in ev if abs(e.imag)<=1e-9]
    lc=abs(cx[0]) if cx else None
    l3=min(re,key=abs) if re else None
    if cx:
        print(f"  {av:.6f} {zv:11.4f} {lc:10.5f} {lamR:10.5f} {l3:10.5f}    {abs(l3)/lamR:8.5f}    {np.angle(cx[0])/np.pi:8.5f}")
    else:
        print(f"  {av:.6f} {zv:11.4f}   all three real: {sorted(re)}   lamR={lamR:.5f}")
print("\n  a^2 (predicted |lam_3|/lam_R on the curve):")
for av in [0.3,0.5,0.65,0.70,0.7166]: print(f"    a={av}: a^2={av**2:.5f}")
