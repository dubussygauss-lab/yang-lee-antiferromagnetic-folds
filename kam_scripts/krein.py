import numpy as np, itertools
np.seterr(all='ignore')
def pieces(L):
    cfg=list(itertools.product([1,-1],repeat=L))
    row=lambda c: sum(c[i]*c[i+1] for i in range(L-1))
    return cfg,row
def Tc(L,a,z):                                   # original (complex on z<0)
    cfg,row=pieces(L); al=complex(a)**0.5; ze=complex(z)**0.5
    n=len(cfg)
    return np.array([[al**(sum(cfg[i][m]*cfg[j][m] for m in range(L))+(row(cfg[i])+row(cfg[j]))/2)
                      *ze**((sum(cfg[i])+sum(cfg[j]))/2) for j in range(n)] for i in range(n)])
def Mreal(L,a,x):                                # z = -x , x>0 :  T ~ (i^L-phase) * S R , real
    cfg,row=pieces(L); A=np.sqrt(a); Z=np.sqrt(x); n=len(cfg)
    R=np.array([[A**(sum(cfg[i][m]*cfg[j][m] for m in range(L))+(row(cfg[i])+row(cfg[j]))/2)
                 *Z**((sum(cfg[i])+sum(cfg[j]))/2) for j in range(n)] for i in range(n)])
    mag=np.array([sum(c) for c in cfg])
    S=np.array([(-1)**((m+L)//2) for m in mag],dtype=float)   # D^2 up to overall phase
    return (S[:,None]*R)                                       # = S R , REAL

print("=== T on z<0 is similar to a REAL matrix S R  (S = signature, R real symmetric) ===")
for L in [2,3,4]:
    for a,x in [(0.5,3.7),(2.0,0.31)]:
        e1=np.sort_complex(np.linalg.eigvals(Tc(L,a,-x)))
        e2=np.linalg.eigvals(Mreal(L,a,x))
        # allow an overall phase i^L
        best=min(np.max(np.abs(np.sort_complex(e2*ph)-e1)) for ph in [1,1j,-1,-1j])
        print(f"  L={L} a={a} z=-{x}: spectra agree up to a global phase? "
              f"max dev = {best:.2e}   S R real: {np.allclose(Mreal(L,a,x).imag,0)}")

print("\n=== consequence: eigenvalues are REAL or in conjugate pairs; ===")
print("    exceptional points = a conjugate pair merging onto the real axis.\n")
def ncomplex(L,a,x):
    ev=np.linalg.eigvals(Mreal(L,a,x)); return int(np.sum(np.abs(ev.imag)>1e-9))
for L in [2,3,4]:
    print(f"  L={L}: # non-real eigenvalues of S R along z=-x")
    for a in [3.0,1.5,1.05,0.95,0.7,0.5,0.3]:
        cnt=[ncomplex(L,a,x) for x in np.geomspace(1e-3,1e3,25)]
        tag='FM' if a>1 else 'AF'
        print(f"     a={a:5.2f} {tag}: non-real count over x range = {min(cnt)}..{max(cnt)}")
