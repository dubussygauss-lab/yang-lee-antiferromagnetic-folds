import sympy as sp, numpy as np, pickle
a,z=sp.symbols('a z')
F=sp.sympify(pickle.load(open('F.pkl','rb')))
print("=== the quartic on z=-1 : a^4+4a^3+10a^2+4a+1 (palindromic) ===")
s=sp.symbols('s'); print("   a+1/a = s  ->  s^2+4s+8=0  ->  s =", sp.solve(s**2+4*s+8,s))
rts=sp.solve(a**4+4*a**3+10*a**2+4*a+1,a)
for r in rts: print("     a =", sp.nsimplify(sp.N(r,8)), "  |a| =", sp.N(abs(r),6))
print("   -> all complex; on z=-1 the ONLY real-temperature degeneracy is a=1.")

print("\n=== singular points of F(a,z)=0  (F=F_a=F_z=0) via resultants ===")
Fa=sp.diff(F,a); Fz=sp.diff(F,z)
R1=sp.factor(sp.resultant(F,Fz,z)); R2=sp.factor(sp.resultant(F,Fa,z))
G=sp.factor(sp.gcd(sp.Poly(R1,a),sp.Poly(R2,a)).as_expr())
print("   gcd of the two resultants in a, factored:")
for f,e in sp.factor_list(G)[1]: print(f"      [mult {e}]  {f}")

print("\n=== does the degeneracy curve meet REAL NEGATIVE z at real a in (0,1)? ===")
Fp=sp.Poly(F,z); co=[sp.lambdify(a,c,'numpy') for c in Fp.all_coeffs()]
for av in [0.9,0.7,0.5,0.41421,0.3,0.15,0.05]:
    cc=[float(np.real(complex(f(av)))) if abs(complex(f(av)).imag)<1e-12 else complex(f(av)) for f in co]
    r=np.roots(cc)
    negreal=[x.real for x in r if abs(x.imag)<1e-9 and x.real<0]
    print(f"   a={av:7.5f}: real-negative z roots = "
          +(", ".join(f"{x:.6f}" for x in sorted(negreal)) if negreal else "none"))
for av in [3.0,1.5,1.05]:
    cc=[float(np.real(complex(f(av)))) for f in co]; r=np.roots(cc)
    negreal=[x.real for x in r if abs(x.imag)<1e-9 and x.real<0]
    print(f"   a={av:7.5f} (FM): real-negative z roots = "
          +(", ".join(f"{x:.6f}" for x in sorted(negreal)) if negreal else "none"))
