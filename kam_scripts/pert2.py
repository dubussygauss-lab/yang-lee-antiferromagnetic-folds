import numpy as np, itertools
from blocks import Tfull, orbits, statics
np.seterr(all='ignore')

# ---- CORRECT first-order operator ----
# T = D M D ;  D = D0 (1 + (t/2) R + ...) with R=diag(row(sigma)) ; D0 = d^{(x)L}
# T0 = v v^T (v = w^{(x)L}, w=(z^{1/4},z^{-1/4})) ,  lam0 = c^L , c = z^{1/2}+z^{-1/2}
# T1 = (1/2)(R T0 + T0 R) + B ,   B = sum_i (x)_{j!=i} w w^T  (x)  Z'_i , Z'=diag(z^{1/2},-z^{-1/2})
# P = I - v v^T / (v^T v)  kills BOTH R-terms  =>   P T1 P = P B P.
# (my earlier hand-reduced 2x2 was nilpotent because I never applied P.)
def firstorder(L,z):
    z=complex(z); w=np.array([z**0.25, z**-0.25]); Zp=np.diag([z**0.5, -z**-0.5])
    ww=np.outer(w,w)
    B=np.zeros((2**L,2**L),dtype=complex)
    for i in range(L):
        ops=[ww]*L; ops[i]=Zp
        K=np.array([[1.0+0j]])
        for o in ops: K=np.kron(K,o)
        B+=K
    v=np.array([1.0+0j])
    for _ in range(L): v=np.kron(v,w)
    lam0=v@v
    P=np.eye(2**L)-np.outer(v,v)/lam0
    return np.linalg.eigvals(P@B@P), lam0

def exact_sub(L,a,z,n=6):
    ev=np.linalg.eigvals(Tfull(L,a,z))
    return np.sort(np.abs(ev))[::-1][:n]

print("=== first-order eigenvalues: P B P   vs   exact/t ===")
L=6; z=-0.35+0.21j
mu,lam0=firstorder(L,z)
mu=np.sort(np.abs(mu))[::-1]
print(f"  L={L} z={z}   lam0=c^L = {lam0:.6f}  |lam0|={abs(lam0):.6f}")
print(f"  |eig(PBP)| top4 = "+", ".join(f"{x:.6f}" for x in mu[:4]))
for u in [3e-3,1e-3,3e-4,1e-4]:
    a=np.exp(2*u); t=np.tanh(u)
    e=exact_sub(L,a,z)
    print(f"   t={t:.1e}: exact[1:4]/t = "+", ".join(f"{x/abs(t):.6f}" for x in e[1:4]))
