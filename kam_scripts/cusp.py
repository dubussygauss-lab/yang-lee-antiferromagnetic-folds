import sympy as sp, pickle, time
ax,ay,z=sp.symbols('a_x a_y z')
F=sp.sympify(pickle.load(open('Faniso_2_3.pkl','rb')))
print("=== L=2 N=3 anisotropic: discriminant curve Delta(ax,ay)=Res_z(F,F_z) ===")
D=sp.factor(sp.resultant(F,sp.diff(F,z),z))
core=1
for f,e in sp.factor_list(D)[1]:
    f=sp.expand(f)
    if f in (ax,ay) or f in (ax-1,ax+1,ay-1,ay+1): continue
    if not (f.has(ax) or f.has(ay)): continue
    core*=f
    print(f"   nontrivial factor [m{e}]: deg_ax={sp.degree(f,ax)}, deg_ay={sp.degree(f,ay)}")
core=sp.expand(core)
print("   core Delta =", sp.factor(core))

print("\n=== singular points of Delta : Delta = d/dax = d/day = 0  (= cusps A2 or nodes) ===")
t0=time.time()
Dx=sp.diff(core,ax); Dy=sp.diff(core,ay)
R1=sp.factor(sp.resultant(core,Dx,ay))
R2=sp.factor(sp.resultant(core,Dy,ay))
G=sp.gcd(sp.Poly(R1,ax),sp.Poly(R2,ax)).as_expr()
print(f"   gcd of resultants in a_x, factored:  [{time.time()-t0:.0f}s]")
for f,e in sp.factor_list(sp.factor(G))[1]:
    f=sp.expand(f)
    if not f.has(ax): continue
    pol=sp.Poly(f,ax); rr=[float(sp.N(r,12)) for r in pol.real_roots()]
    print(f"      [m{e}] deg{pol.degree()}  real roots: {[round(x,8) for x in rr]}")
