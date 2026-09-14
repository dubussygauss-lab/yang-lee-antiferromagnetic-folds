import numpy as np
exec(open('scan2.py').read().split('print("=== T points')[0])
print("=== SQUARE lattice: are the 2 T points clean? ===")
for a in [0.60,0.30]:
    w=findT(4,a,'square',ng=6)
    for z in w:
        m=np.sort(np.abs(np.linalg.eigvals(T(4,a,z,'square'))))[::-1]
        print(f"  a={a}  z={z:.6f}  res={resid(4,a,z,'square'):.1e}"
              f"  ratios={[round(x/m[0],6) for x in m[:5]]}  cond={m[0]/m[-1]:.1e}")

print("\n=== bisect threshold a* (square, L=4), 10 steps ===")
lo,hi=0.60,0.95
for _ in range(10):
    mid=0.5*(lo+hi)
    if len(findT(4,mid,'square',ng=5))>0: lo=mid
    else: hi=mid
    print(f"   [{lo:.5f}, {hi:.5f}]")
print(f"  a* ~ {0.5*(lo+hi):.5f}    a_c(AF, 2D) = sqrt2-1 = {np.sqrt(2)-1:.5f}")
