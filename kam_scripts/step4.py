import numpy as np

def branches(a, ns=400001):
    s = np.linspace(0,1,ns)
    R = 4*s*(1-1/a**2) - 2
    d = np.sqrt(R.astype(complex)**2-4)
    return s, (R+d)/2, (R-d)/2

print("=== the two branches always meet at s=0 (z=-1). Where else can they meet? ===")
print("    they meet iff R^2=4.  R=-2 <=> s=0 (always).  R=+2 <=> s* = a^2/(a^2-1).")
print("    s* in (0,1) and REAL  <=>  a purely imaginary.   -> locus closes into a LOOP\n")

def selftouch(a):
    """min distance between the two branches for s>0 (excluding the s=0 anchor)."""
    s,zp,zm = branches(a, 200001)
    m = s>0.02
    return np.abs(zp[m]-zm[m]).min()

print("  a                       min|z_+ - z_-| for s>0     s* = a^2/(a^2-1)")
for a in [3.0, 0.3, 1+1j, 0.3+0.9j, 0.05+1.0j, 1j, 2j, 0.5j, 0.02+2j]:
    st = a**2/(a**2-1)
    print(f"  {str(a):>12}    {selftouch(a):.6f}                  {st:.4f}")

print("\n=== is it a crossing (transversal) or a tangency? look at a=1j ===")
a=1j; s,zp,zm=branches(a,2000001)
i=np.argmin(np.abs(zp-zm)[s>0.02])+np.searchsorted(s,0.02)
print(f"   s* predicted {(a**2/(a**2-1)).real:.6f}, found s={s[i]:.6f}, z={zp[i]:.6f} (expect z=+1)")
for ds in [1e-3, 1e-4]:
    j=np.searchsorted(s, s[i]+ds); k=np.searchsorted(s, s[i]-ds)
    v1 = zp[j]-1; v2 = zp[k]-1
    print(f"   ds={ds:.0e}: tangent dirs arg = {np.angle(v1)/np.pi:.4f} pi , {np.angle(v2)/np.pi:.4f} pi"
          f"   -> angle between = {abs(np.angle(v1/v2))/np.pi:.4f} pi")

print("\n=== summary of the surface  G(a,z)=a^2(z+1)^2/(4z(a^2-1)) in [0,1] ===")
print("   fold curve 1 : z=-1, any a          (G=0, always on the locus)")
print("   fold curve 2 : z=+1, a in i*R       (G=a^2/(a^2-1) in [0,1] only there)")
print("   indeterminacy: (a,z)=(+-1,-1)       (G=0/0  -> blow-up, exceptional divisor = s)")
