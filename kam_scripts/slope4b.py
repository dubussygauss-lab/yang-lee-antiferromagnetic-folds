import numpy as np, sympy as sp
u,lam=sp.symbols('u lambda')
CP={4: sp.expand(-(lam+u)*(-lam**2+lam*u+lam+u)),
    6: sp.expand((lam+u)*(-lam**2-lam*u**2-lam*u+u**3)*(-lam**5+lam**4*u**2+2*lam**4*u+lam**4+2*lam**3*u**3+5*lam**3*u**2+2*lam**3*u-2*lam**2*u**5-4*lam**2*u**4+lam**2*u**2-2*lam*u**5-2*lam*u**4+u**6))}
F={L:sp.lambdify(u,sp.Poly(cp,lam).all_coeffs(),'numpy') for L,cp in CP.items()}
def gap(L,z):
    r=np.roots(np.array(F[L](complex(z)),dtype=complex))
    m=np.sort(np.abs(r))[::-1]
    return np.log(m[0]/m[1]) if m[1]>1e-300 else np.inf
print("=== L=4 slope4 charpoly == L=2 slope3 charpoly ? ===")
print("   ", sp.simplify(CP[4]-sp.expand((lam+u)*(lam**2-lam*u-lam-u)))==0)
print("\n=== gap on the ray arg u = 3pi/4 ===")
for L in [4,6]:
    print(f"  L={L}: "+"  ".join(f"|u|={r}:{gap(L,r*np.exp(0.75j*np.pi)):.5f}" for r in [1.2,1.8,2.4142,3.2,5.0]))
print("\n=== upper half-plane scan ===")
for L in [4,6]:
    rr=np.geomspace(0.05,60,200); th=np.linspace(0.03,np.pi-0.03,180)
    G=np.array([[gap(L,r*np.exp(1j*t)) for r in rr] for t in th])
    i,j=np.unravel_index(np.argmin(G),G.shape)
    s=np.sign(G-1e-9)
    off=bool(np.any(np.diff(s,axis=0)!=0) or np.any(np.diff(s,axis=1)!=0))
    print(f"  L={L}: min gap {G.min():.2e} at |u|={rr[j]:.4f}, arg/pi={th[i]/np.pi:.4f}; off-axis curve: {off}")
