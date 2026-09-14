import numpy as np, itertools
np.seterr(all='ignore')
def T(L,a,z):
    cfg=list(itertools.product([1,-1],repeat=L))
    al=complex(a)**0.5; ze=complex(z)**0.5
    row=lambda c: sum(c[i]*c[i+1] for i in range(L-1))
    n=len(cfg); M=np.zeros((n,n),dtype=complex)
    for i,s in enumerate(cfg):
        for j,t in enumerate(cfg):
            M[i,j]=al**(sum(s[m]*t[m] for m in range(L))+(row(s)+row(t))/2)*ze**((sum(s)+sum(t))/2)
    return M
def disc(L,a,z):
    ev=np.linalg.eigvals(T(L,a,z)); n=len(ev)
    d=1+0j
    for i in range(n):
        for j in range(i+1,n): d*= (ev[i]-ev[j])**2
    return d
def zeros_on_negaxis(L,a,lo=-1e4,hi=-1e-4,N=40000):
    xs=-np.geomspace(-lo,-hi,N)          # negative real z
    v=np.array([disc(L,a,x) for x in xs])
    # remove the overall complex monomial: use the phase-corrected real part
    ph=np.exp(-1j*np.angle(v[np.argmax(np.abs(v))]))
    r=np.real(v*ph)/np.max(np.abs(v))
    s=np.sign(r); idx=np.where(np.diff(s)!=0)[0]
    return [0.5*(xs[i]+xs[i+1]) for i in idx]

print("=== validate on L=2 against the exact quartic roots ===")
for a in [0.9,0.5,0.3]:
    print(f"  a={a}: numeric sign changes of disc on z<0 -> "
          +", ".join(f"{x:.5f}" for x in sorted(zeros_on_negaxis(2,a))))
print("\n=== L=3 (free transverse), 8x8 ===")
for a in [0.9,0.7,0.5,0.3,0.15]:
    r=zeros_on_negaxis(3,a)
    print(f"  a={a:5.2f} (AF): {len(r)} crossing(s)  "+", ".join(f"{x:.5f}" for x in sorted(r))[:90])
for a in [1.05,1.5,3.0]:
    r=zeros_on_negaxis(3,a)
    print(f"  a={a:5.2f} (FM): {len(r)} crossing(s)  "+", ".join(f"{x:.5f}" for x in sorted(r))[:90])
print("\n=== L=4 spot check ===")
for a in [0.5,2.0]:
    r=zeros_on_negaxis(4,a,N=8000)
    print(f"  a={a} : {len(r)} crossing(s)")
