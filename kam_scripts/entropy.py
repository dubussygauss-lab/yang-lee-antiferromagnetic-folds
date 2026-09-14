import numpy as np
from big import build_M
print("=== bookkeeping ===")
print("  full config space of the L x N cylinder : 2^(L*N)")
print("  transfer over COLUMNS along N           : 2^L states, Ztilde = tr(T^N)")
print("  on the Newton edge (a->0)               : only F_L columns survive, E_N(u)=tr(M(u)^N)\n")
print("  L   2^L    F_L   F_L/2^L    Lambda=lead eig M(1)   (1/L)ln Lambda   ln(Lambda)/... ")
for L in range(3,14):
    n,ent,upk,mm=build_M(L,4,verbose=False)
    M=np.zeros((n,n))
    for i,j,e in ent: M[i,j]+=1.0            # u=1
    lam=np.max(np.abs(np.linalg.eigvals(M))).real
    print(f"  {L:2d} {2**L:6d}  {n:5d}   {n/2**L:.4f}      {lam:.6f}            {np.log(lam)/L:.6f}",flush=True)
print("\n  Lambda is the per-column growth of the number of minimal-A configurations;")
print("  (1/L) ln Lambda -> residual entropy per site of the Newton-edge ground manifold.")
phi=(1+5**0.5)/2
print(f"\n  F_L/2^L = (phi/2)^L up to constants, phi/2 = {phi/2:.6f}  -> vanishes exponentially")
