import numpy as np, itertools
from fix68 import coeffs
def mult(L,N):
    c=coeffs(L,N,1j); p=c[::-1]; sc=np.max(np.abs(p)); k=0
    while len(p)>=3:
        q,r=np.polydiv(p,np.array([1,0,1],dtype=complex))
        if np.max(np.abs(r))<1e-6*sc: p=q; k+=1
        else: break
    return k
print("=== multiplicity of w=0 in G(i,.)   (rows L, cols N) ===")
Ns_cap=52
cols=[3,4,5,6,7,8,9,10,12]
print("   L\\N "+" ".join(f"{n:4d}" for n in cols))
for L in range(2,10):
    row=[]
    for N in cols:
        if L*N>Ns_cap or (1<<L)>512: row.append("   .")
        else:
            try: row.append(f"{mult(L,N):4d}")
            except Exception: row.append("   ?")
    print(f"   {L:2d}  "+" ".join(row),flush=True)
