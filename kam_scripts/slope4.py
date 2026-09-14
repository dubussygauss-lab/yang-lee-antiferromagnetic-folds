import numpy as np, sympy as sp
u,lam=sp.symbols('u lambda')
CP={
 2: lam-1,
 4: sp.expand(-(lam+u)*(-lam**2+lam*u+lam+u)),
 6: sp.expand((lam+u)*(-lam**2-lam*u**2-lam*u+u**3)*(-lam**5+lam**4*u**2+2*lam**4*u+lam**4+2*lam**3*u**3+5*lam**3*u**2+2*lam**3*u-2*lam**2*u**5-4*lam**2*u**4+lam**2*u**2-2*lam*u**5-2*lam*u**4+u**6)),
}
print("=== degrees: 1,3,8,21 = F_2,F_4,F_6,F_8 (even-index Fibonacci) ===")
print("   so states = F_L holds for even L on the slope-4 edge too\n")
print("=== L=4 slope 4 has EXACTLY the L=2 slope-3 char poly ===")
A=sp.expand(-(lam+u)*(-lam**2+lam*u+lam+u))
B=sp.expand((lam+u)*(lam**2-lam*u-lam-u))
print("   identical:",sp.simplify(A-B)==0, "  =>", sp.factor(B))
def gap(cp,z):
    p=sp.Poly(cp.subs(u,sp.nsimplify(0)+sp.Float(z.real,20)+sp.I*sp.Float(z.imag,20)),lam)
    r=np.roots([complex(c) for c in p.all_coeffs()])
    m=np.sort(np.abs(r))[::-1]
    return np.log(m[0]/m[1]) if m[1]>0 else np.inf
print("\n=== so L=4 slope 4 MUST inherit the ladder's off-axis branch. check: ===")
for L in [4,6]:
    print(f"  L={L}: gap on the ray arg u = 3pi/4")
    for rr in [1.2,1.8,2.4142,3.2,5.0]:
        z=rr*np.exp(0.75j*np.pi)
        print(f"     |u|={rr:7.4f}: {gap(CP[L],z):.6f}")
print("\n  -> my earlier locus.py reported 'no off-axis component' for slope 4.")
print("     that scan was wrong/insensitive; the L=4 branch is there by identity with L=2.")
print("\n=== scan the whole upper half-plane for L=6 slope 4 ===")
rr=np.geomspace(0.05,60,160); th=np.linspace(0.03,np.pi-0.03,140)
G=np.array([[gap(CP[6],r*np.exp(1j*t)) for r in rr] for t in th])
i,j=np.unravel_index(np.argmin(G),G.shape)
print(f"   min gap {G.min():.3e} at |u|={rr[j]:.4f}, arg/pi={th[i]/np.pi:.4f}")
s=np.sign(G-1e-9)
print("   sign changes present (off-axis equimodular curve):",
      bool(np.any(np.diff(s,axis=0)!=0) or np.any(np.diff(s,axis=1)!=0)))
