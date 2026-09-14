import numpy as np
from blocks import Tfull
np.seterr(all='ignore')
# FOUND THE BUG: the O(t) term of prod_i(1+t s_i s'_i) puts, on site i, the matrix
# [[1,-1],[-1,1]] = q q^T with q=(1,-1)  --  a RANK-ONE outer product, NOT diag(1,-1).
# Hence  B = sum_i (x)_{j!=i} w w^T  (x)  (y y^T)_i ,  y = d q = (z^{1/4}, -z^{-1/4}).
# With  c=w.w=z^{1/2}+z^{-1/2},  s=w.y=z^{1/2}-z^{-1/2},  c^2-s^2=4 :
#   psi_i = w^(x)(i-1) (x) y (x) w^(x)(L-i) ,   P psi_i . P psi_j = (c^2-s^2) c^{L-2} d_ij = 4 c^{L-2} d_ij
#   => P B P = 4 c^{L-2} * (identity on an L-dim space)
# FIRST-ORDER RESULT:  lam_k = 4 t c^{L-2} + O(t^2)  for EVERY momentum k  (L-fold degenerate)
def c_of(z): z=complex(z); return z**0.5+z**-0.5
print("=== verify  lam_sub / t  ->  4 c^{L-2}   ===")
for L,z in [(4,-0.35+0.21j),(6,-0.35+0.21j),(6,0.4+0.9j),(8,-0.2+0.5j)]:
    c=c_of(z); pred=abs(4*c**(L-2))
    print(f"  L={L} z={z}:  prediction |4c^(L-2)| = {pred:.8f}")
    for u in [1e-3,3e-4,1e-4]:
        a=np.exp(2*u); t=np.tanh(u)
        e=np.sort(np.abs(np.linalg.eigvals(Tfull(L,a,z))))[::-1]
        print(f"     t={t:.0e}: exact/|t| top-{L} sub = "
              +", ".join(f"{x/abs(t):.6f}" for x in e[1:min(L+1,5)]))
print("\n=== consequence: T-point condition at leading order ===")
print("    |lam0| = |lam_k|  <=>  |c^L| = 4|t||c^{L-2}|  <=>  |c|^2 = 4|t| ,  c=(z+1)/sqrt(z)")
print("    => the T-point locus collapses onto  |z+1|^2/|z| = 4|t|  as t->0,")
print("       a small circle of radius ~2 sqrt|t| about z=-1.  It has solutions for")
print("       EITHER sign of t, so leading order does NOT explain the FM/AF asymmetry.")
for a in [0.9,0.95,0.99]:
    u=0.5*np.log(a); t=np.tanh(u)
    print(f"    a={a}: |t|={abs(t):.5f}  predicted |c| = {2*np.sqrt(abs(t)):.5f}"
          f"   (|z+1| ~ {2*np.sqrt(abs(t)):.4f} near z=-1)")
