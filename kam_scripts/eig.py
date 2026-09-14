import numpy as np, itertools
def T_ii(L):
    C=np.array(list(itertools.product([1,-1],repeat=L)))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=(C==1).sum(1); inter=(C[:,None,:]==C[None,:,:]).sum(2)
    e=inter+intra[None,:]+up[None,:]
    return (1j)**e
print("=== eigenvalues of T(i,i) ===")
for L in range(2,8):
    ev=np.linalg.eigvals(T_ii(L))
    nz=ev[np.abs(ev)>1e-9]
    mods=np.sort(np.unique(np.round(np.abs(nz),8)))[::-1]
    print(f"\n  L={L}: {len(ev)} eigenvalues, {len(ev)-len(nz)} zero, distinct moduli {len(mods)}")
    print(f"     moduli: {[float(x) for x in mods[:6]]}")
    top=nz[np.abs(np.abs(nz)-mods[0])<1e-7]
    args=np.sort(np.round(np.angle(top)/np.pi,6))
    print(f"     top-modulus eigenvalues: {len(top)},  arg/pi = {list(args)}")
    r=np.abs(nz)/mods[0]
    print(f"     modulus ratios to top: {sorted(set(np.round(r,6)))[:8]}")
