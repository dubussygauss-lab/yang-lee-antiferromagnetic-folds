import sympy as sp, numpy as np, pickle
ax,ay,z=sp.symbols('a_x a_y z')
from foldcurve import C
P=sp.Poly(C,ay); co=[sp.lambdify(ax,c,'numpy') for c in P.all_coeffs()]
def roots_ay(X,lo=0,hi=1):
    c=np.array([float(f(X)) for f in co]); r=np.roots(np.trim_zeros(c,'f'))
    return sorted(x.real for x in r if abs(x.imag)<1e-7*max(abs(x),1) and lo<x.real<hi)
print("=== fine trace near the endpoint ===")
for X in np.arange(0.70,0.80,0.01):
    print(f"   a_x={X:.3f}: a_y = {[round(v,6) for v in roots_ay(X)]}")
print("\n=== bisect the endpoint ===")
lo,hi=0.70,0.80
for _ in range(30):
    m=0.5*(lo+hi)
    if roots_ay(m): lo=m
    else: hi=m
print(f"   endpoint a_x* = {0.5*(lo+hi):.8f},  a_y there = {roots_ay(lo)}")
print("\n=== the other end (a_x -> 0) ===")
for X in [1e-2,1e-3,1e-4,1e-5]:
    print(f"   a_x={X:g}: a_y = {[round(v,8) for v in roots_ay(X)]}")
print("\n=== is the endpoint a CUSP (two branches merging)? look just inside ===")
for X in [0.7690,0.7695,0.76975,0.769875]:
    r=roots_ay(X)
    print(f"   a_x={X:.6f}: {[round(v,8) for v in r]}   (count {len(r)})")
