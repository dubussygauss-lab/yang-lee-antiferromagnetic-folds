import numpy as np, itertools

def transfer(L, a, z, lattice='square'):
    """L-wide cylinder (periodic transverse), symmetric transfer matrix.
       a=e^{2K}, z=e^{2B}.  exp(K*s)=a**(s/2), exp(B*s)=z**(s/2).
       square: bonds within row (i,i+1) and between rows (i,i).
       tri   : square + one diagonal (i, i+1) between rows."""
    cfg = np.array(list(itertools.product([1,-1],repeat=L)))
    n = len(cfg)
    row = np.array([sum(c[i]*c[(i+1)%L] for i in range(L)) for c in cfg])   # intra-row energy
    mag = cfg.sum(1)
    inter = cfg @ cfg.T                                                     # sum_i s_i s'_i
    if lattice=='tri':
        shifted = np.roll(cfg,-1,axis=1)
        inter = inter + cfg @ shifted.T                                     # + sum_i s_i s'_{i+1}
    A = np.asarray(a,dtype=complex); Z = np.asarray(z,dtype=complex)
    T = A**(inter/2.0) * (A**(row/4.0))[:,None] * (A**(row/4.0))[None,:] \
        * (Z**(mag/4.0))[:,None] * (Z**(mag/4.0))[None,:]
    return T

def top_moduli(L,a,z,k=3,lattice='square'):
    ev = np.linalg.eigvals(transfer(L,a,z,lattice))
    m = np.sort(np.abs(ev))[::-1]
    return m[:k]

# ---------- sanity: L=1 must reproduce the exact 1D chain ----------
print("=== sanity: L=1 cylinder == 1D chain (compare with closed form) ===")
for a in [3.0, 0.3]:
    for zz in [np.exp(1j*1.0), -2.5]:
        T = transfer(1,a,zz)
        ev = np.linalg.eigvals(T); p=ev.sum(); q=ev.prod()
        G = a**2*(zz+1)**2/(4*zz*(a**2-1))
        print(f"  a={a}, z={zz:.3f}:  p^2/4q = {p**2/(4*q):.8f}   G = {G:.8f}   diff {abs(p**2/(4*q)-G):.1e}")

# ---------- check 1: FERROMAGNET must give |z|=1 (Lee-Yang circle theorem) ----------
print("\n=== check 1: FM square strip -> equimodular locus must be |z|=1 ===")
for L in [3,4]:
    a=3.0; bad=0; tested=0
    for th in np.linspace(0.05,np.pi-0.05,40):
        z=np.exp(1j*th); m=top_moduli(L,a,z)
        tested+=1
        if abs(m[0]-m[1])/m[0] > 1e-9: bad+=1
    print(f"  L={L}, a=3.0: on |z|=1, fraction NOT equimodular = {bad}/{tested}"
          f"   (expect most of arc equimodular near z=-1)")
    # sample just off the circle
    off=[abs(top_moduli(L,a,r*np.exp(1j*2.5))[0]-top_moduli(L,a,r*np.exp(1j*2.5))[1]) for r in [0.9,1.1]]
    print(f"        off-circle |lam1|-|lam2| at r=0.9,1.1 : {off[0]:.4g}, {off[1]:.4g}  (must be >0)")
