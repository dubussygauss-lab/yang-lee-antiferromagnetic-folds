import numpy as np
from tm2d import transfer, top_moduli

def gap(L,a,z,lattice='square'):
    m=top_moduli(L,a,z,3,lattice); return np.log(m[0])-np.log(m[1])

print("=== check 2 (Kim, PRL 93, 130604): AF square-lattice locus should CUT the")
print("    positive real z axis for a < a_c = sqrt(2)-1 = 0.41421, giving +-H_c ===")
ac=np.sqrt(2)-1
for L in [4,6]:
    print(f"  L={L}:")
    for a in [0.60,0.45,0.41,0.35,0.20,0.10]:
        xs=np.linspace(0.02,1.0,600)          # positive real axis, z in (0,1]
        g=np.array([gap(L,a,x) for x in xs])
        cuts=np.where(np.diff(np.sign(g-1e-12))!=0)[0]
        hit = g.min()<1e-9
        loc = xs[np.argmin(g)]
        print(f"    a={a:5.2f} ({'AF, a<ac' if a<ac else 'AF, a>ac'}):  min gap on (0,1] = {g.min():.3e}"
              f"  at z={loc:.4f}   -> touches axis: {hit}")

print("\n=== check 3: AF locus is NOT on |z|=1 (circle theorem fails) ===")
L=4
for a in [0.3,0.1]:
    off=[gap(L,a,np.exp(1j*t)) for t in np.linspace(0.2,np.pi-0.2,20)]
    print(f"  a={a}: min gap on |z|=1 = {min(off):.4e}   (FM had 0 everywhere)")
