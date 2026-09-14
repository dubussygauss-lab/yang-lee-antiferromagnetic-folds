import numpy as np
exec(open('scan2.py').read().split('print("=== T points')[0])
print("=== validate: are the triangular a=0.15 'T points' real? ===")
w=findT(4,0.15,'tri',ng=7)
print(f"  {len(w)} candidates. residual + top-4 modulus ratios + conditioning:")
for z in sorted(w,key=abs)[:8]:
    M=T(4,0.15,z,'tri'); m=np.sort(np.abs(np.linalg.eigvals(M)))[::-1]
    print(f"   z={z: .6e}  res={resid(4,0.15,z,'tri'):.1e}  ratios={[round(x/m[0],5) for x in m[:4]]}"
          f"  cond|l1/l16|={m[0]/m[-1]:.1e}")
