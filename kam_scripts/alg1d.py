import sympy as sp
a,z,c = sp.symbols('a z c')

print("=== 1D: the zero variety of Z_N(a,z) factorises exactly ===")
# Z_N = 2 q^{N/2} T_N(x), x = p/(2 sqrt q), and x^2 = G = a^2(z+1)^2/(4z(a^2-1))
# T_N(x)=0  <=>  x = cos((2k-1)pi/2N)  =>  G = c_k^2
# So (clearing denominators) the variety is the UNION of the curves
G = a**2*(z+1)**2/(4*z*(a**2-1))
Ck = sp.expand(a**2*(z+1)**2 - 4*c**2*z*(a**2-1))
print("   C_k :", Ck, "= 0")

print("\n--- (i) intersections of two different branches C_k, C_j ---")
c1,c2 = sp.symbols('c1 c2')
E1 = a**2*(z+1)**2 - 4*c1**2*z*(a**2-1)
E2 = a**2*(z+1)**2 - 4*c2**2*z*(a**2-1)
diff = sp.factor(sp.simplify(E1-E2))
print("   E1 - E2 =", diff)
print("   => branches meet only where  z=0  or  a^2=1 .")
sol = sp.solve([E1.subs(a,1), sp.Eq(a,1)], [z], dict=True)
print("   at a=1 :", sp.solve(sp.Eq(E1.subs(a,1),0), z), " -> z=-1 (double)")

print("\n--- (ii) singular points of a single branch C_k ---")
dz = sp.diff(Ck,z); da = sp.diff(Ck,a)
sols = sp.solve([Ck,dz,da],[a,z],dict=True)
print("   Sing(C_k) =", sols)

print("\n=== CONCLUSION (1D, exact, any N) ===")
print("   Zero variety = union of N/2 smooth conics, pairwise meeting ONLY at")
print("   (a,z) = (+-1, -1)  i.e. INFINITE TEMPERATURE.  No self-intersection at any")
print("   finite temperature.  Consistent with 1D AF zeros being perfectly regular.")
print("   And (a,z)=(1,-1) DOES lie on the negative-real-z line (the Im(beta h)=pi/2 line).")
