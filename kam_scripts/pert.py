import numpy as np
from blocks import Tfull
from fast2 import prep
np.seterr(all='ignore')

# ---- exact structure ----
# T = D M D ,  M[s,s'] = exp(u s.s') = (cosh u)^L prod_i (1 + t s_i s'_i),  t = tanh u,
#   D = (x) diag(z^{1/4}, z^{-1/4}) * (1+O(u)).
# t=0 : M = all-ones = rank 1  ->  T rank 1, lam0 = c^L with c = z^{1/2}+z^{-1/2}.
# O(t): T1/t = sum_i (x)_{j!=i} w w^T  (x)  diag(z^{1/2},-z^{-1/2})_i ,  w=(z^{1/4},z^{-1/4}).
# Fourier in i: for EVERY k != 0 the k-dependence cancels -> the SAME 2x2 block:
def A2(L,z):
    z=complex(z); c=np.sqrt(z)+1/np.sqrt(z); C=c**(L-2)
    return np.array([[c*np.sqrt(z)*C - z*C , -np.sqrt(z)*C],
                     [C/np.sqrt(z)         , -c*C/np.sqrt(z) + C/z]])

def sector_eigs(L,a,z,k):
    data,row,mag=prep(L,'square'); A=complex(a); Z=complex(z)
    pref=A**(row/4.)*Z**(mag/4.)
    for d in data:
        if d['k']!=k: continue
        IDX=d['IDX']; PH=d['PH']*d['MASK']
        W=A**(d['INT']/2.)*pref[d['IR']][:,None,None]*pref[IDX][None,:,:]
        M=(W*PH[None,:,:]).sum(axis=2)*np.sqrt(np.outer(d['P'],1.0/d['P'])).T
        return np.sort(np.abs(np.linalg.eigvals(M)))[::-1]

print("=== PREDICTION 1: at t=0 the transfer matrix is rank one, lam0=c^L  [verified earlier]")
print("=== PREDICTION 2: to O(t), every momentum sector k!=0 has the SAME two eigenvalues")
print("    (the k-dependence cancels)  ->  momentum splitting is O(t^2), not O(t).\n")
L=6; z=-0.35+0.21j
print(f"  L={L}, z={z}")
print("    t          k=1 top2 (exact)                k=3 top2 (exact)             |k=1 - k=3| / t")
for u in [1e-2,3e-3,1e-3,3e-4]:
    a=np.exp(2*u); t=np.tanh(u)
    e1=sector_eigs(L,a,z,1); e3=sector_eigs(L,a,z,3)
    print(f"   {t:.1e}   {e1[0]:.10f}, {e1[1]:.10f}   {e3[0]:.10f}, {e3[1]:.10f}   {abs(e1[0]-e3[0])/t:.3e}")

print("\n  ratio of the k!=0 leading eigenvalue to t*|eig(A2)|  (should -> 1):")
pred=np.sort(np.abs(np.linalg.eigvals(A2(L,z))))[::-1]
for u in [1e-2,3e-3,1e-3,3e-4,1e-4]:
    a=np.exp(2*u); t=np.tanh(u); e1=sector_eigs(L,a,z,1)
    print(f"    t={t:.1e}:  exact/t = {e1[0]/t:.8f}, {e1[1]/t:.8f}   predicted {pred[0]:.8f}, {pred[1]:.8f}")
