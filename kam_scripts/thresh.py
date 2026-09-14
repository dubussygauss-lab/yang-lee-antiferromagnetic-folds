import numpy as np
exec(open('scan2.py').read().split('print("=== T points')[0])

def nT(L,a,lat,ng=7): return len(findT(L,a,lat,ng))

print("=== bisect the threshold a* where T points first appear (square) ===")
for L in [3,4,5,6]:
    lo,hi=0.30,1.00
    if nT(L,lo,'square')==0: print(f"  L={L}: none even at a=0.30"); continue
    for _ in range(14):
        mid=0.5*(lo+hi)
        if nT(L,mid,'square')>0: lo=mid
        else: hi=mid
    print(f"  L={L}:  a* = {0.5*(lo+hi):.5f}     (AF critical point a_c=sqrt2-1={np.sqrt(2)-1:.5f})")

print("\n=== same for triangular ===")
for L in [3,4,5,6]:
    lo,hi=0.02,1.00
    if nT(L,lo,'tri')==0: print(f"  L={L}: none even at a=0.02"); continue
    for _ in range(14):
        mid=0.5*(lo+hi)
        if nT(L,mid,'tri')>0: lo=mid
        else: hi=mid
    print(f"  L={L}:  a* = {0.5*(lo+hi):.5f}")

print("\n=== verify the triangular explosion at a=0.15 is real, not numerical noise ===")
w=findT(4,0.15,'tri',ng=7)
print(f"  found {len(w)} candidates; check residuals and eigenvalue conditioning:")
for z in sorted(w,key=abs)[:6]:
    m=np.sort(np.abs(np.linalg.eigvals(T(4,0.15,z,'tri'))))[::-1]
    print(f"    z={z:.6f}  |l1..l4|/|l1| = "+", ".join(f"{x/m[0]:.6f}" for x in m[:4])
          +f"   dynamic range |l1|/|l16| = {m[0]/m[-1]:.2e}")
