import numpy as np, sympy as sp

# ---------- exact setup ----------
# H = -J sum s_i s_{i+1} - h sum s_i ,  s=+-1 , periodic chain of N spins
# T(s,s') = exp(K s s' + B(s+s')/2),  K=beta J, B=beta h
# a = e^{2K}   (FM: a>1 ; AF: 0<a<1) ,  z = e^{2B}  (fugacity)
K,B,lam = sp.symbols('K B lam')
T = sp.Matrix([[sp.exp(K+B), sp.exp(-K)],[sp.exp(-K), sp.exp(K-B)]])
p = sp.simplify(T.trace()); q = sp.simplify(T.det())
print("tr T =", sp.simplify(p), "   det T =", sp.simplify(q))

# Z_N = lam_+^N + lam_-^N = 2 q^{N/2} Cheb_N( p/(2 sqrt q) )
# zeros  <=>  p^2/(4q) = cos^2((2k-1)pi/2N) =: c^2
a,z,c,s = sp.symbols('a z c s')
lhs = sp.simplify((p**2/(4*q)).rewrite(sp.exp))
lhs_az = sp.simplify(lhs.subs({sp.exp(2*K):a, sp.exp(2*B):z}).rewrite(sp.exp))
# do the substitution by hand-safe route:
expr = (sp.exp(K+B)+sp.exp(K-B))**2/(4*(sp.exp(2*K)-sp.exp(-2*K)))
expr = sp.simplify(sp.expand(expr))
expr = expr.subs(sp.exp(K), sp.sqrt(a)).subs(sp.exp(B), sp.sqrt(z))
expr = sp.simplify(sp.powsimp(expr, force=True))
print("\np^2/(4 det) =", sp.simplify(expr))

target = a*(z+2+1/z)/(4*(a-1/a))
print("equals  a(z+2+1/z)/(4(a-1/a)) ? ",
      sp.simplify(sp.expand(sp.simplify(expr-target)))==0)

# rearrange:  (z+1)^2 / z = 4 c^2 (1 - a^{-2})
G = a**2*(z+1)**2/(4*z*(a**2-1))
print("\nG(a,z) := a^2 (z+1)^2 / (4 z (a^2-1))")
print("  G == p^2/(4det)? ", sp.simplify(sp.expand(sp.simplify(G-target)))==0)
print("  => LOCUS:  G(a,z) = c^2 in [0,1)")
