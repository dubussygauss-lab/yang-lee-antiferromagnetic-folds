import numpy as np

def locus(a, ns=4001):
    """thermodynamic-limit locus in z-plane: G(a,z)=s for s in [0,1]."""
    s = np.linspace(0,1,ns)
    R = 4*s*(1-1/a**2) - 2
    d = np.sqrt(R.astype(complex)**2-4)
    return np.concatenate([(R+d)/2,(R-d)/2])

print("=== 1. sign check: AF zeros are on the NEGATIVE real axis ===")
for a in [0.5, 0.2, 0.05]:
    Z = locus(a); Zr = Z[abs(Z.imag)<1e-12].real
    print(f"  a={a:5.2f}   all real? {np.all(abs(Z.imag)<1e-12)}   all negative? {np.all(Zr<0)}"
          f"   range [{Zr.min():.4g}, {Zr.max():.4g}]")

print("\n=== 2. FM: on unit circle, arc endpoint (Yang-Lee edge) ===")
for a in [3.0, 1.5, 1.05]:
    Z = locus(a); print(f"  a={a:5.2f}   max||z|-1| = {abs(abs(Z)-1).max():.2e}"
          f"   edge angle = {abs(np.angle(Z)).min()/np.pi:.4f} pi")

print("\n=== 3. the crossover point: a -> 1 (infinite temperature) ===")
for a in [1.5,1.1,1.01,1.001]:
    Z=locus(a); print(f"  a={a:6.4f}  diam of locus = {abs(Z-(-1)).max():.4e}   (collapses onto z=-1)")

print("\n=== 4. blow-up structure at (a,z)=(1,-1):  (z+1)^2 ~ -4 s (a^2-1) ===")
print("    predicted:  z+1 = +- 2 sqrt(-s eps),  eps=a^2-1")
for eps in [1e-4, -1e-4, 1e-4*1j]:
    a=np.sqrt(1+eps); s=0.37
    R=4*s*(1-1/a**2)-2; d=np.sqrt(R**2-4+0j); zz=(R+d)/2
    pred = -1 + 2*np.sqrt(-s*eps+0j)
    print(f"    eps={eps!s:>12}  exact z+1={zz+1:.6e}   approx={pred+1:.6e}")

print("\n=== 5. COMPLEX a : where does the locus change shape? ===")
print("    2nd branch point z=+1 lies on the locus iff  a^2/(a^2-1) in [0,1]")
print("    solve: a^2 = s/(s-1) <= 0  =>  a is PURELY IMAGINARY")
for r in [0.5,1.0,2.0]:
    a=1j*r; val=a**2/(a**2-1)
    print(f"    a={a}   a^2/(a^2-1) = {val:.6f}   (real, in [0,1]? {abs(val.imag)<1e-12 and 0<=val.real<=1})")

print("\n=== 6. topology of the locus as a crosses the imaginary axis ===")
def nbranch(a, ns=200001):
    Z=locus(a,ns)
    # count connected components crudely via jumps along the s-ordered branch
    s=np.linspace(0,1,ns); R=4*s*(1-1/a**2)-2; d=np.sqrt(R.astype(complex)**2-4)
    zp=(R+d)/2
    return np.abs(np.diff(zp)).max()
for a in [0.6+0.4j, 0.2+0.9j, 0.001+1.0j, -0.2+0.9j, -0.6+0.4j]:
    print(f"    a={a}   max jump along branch = {nbranch(a):.4f}")
