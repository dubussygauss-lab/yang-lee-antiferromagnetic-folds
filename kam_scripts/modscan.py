import numpy as np, itertools, time
p=65537; I=256                      # 256^2 = 65536 = -1 mod 65537, so I plays the role of i
def Tmat(L,a,z):
    C=np.array(list(itertools.product([1,-1],repeat=L)))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=(C==1).sum(1); inter=(C[:,None,:]==C[None,:,:]).sum(2)
    ea=(inter+intra[None,:]).astype(np.int64)
    pw_a=np.array([pow(int(a),k,p) for k in range(ea.max()+1)],dtype=np.int64)
    pw_z=np.array([pow(int(z),k,p) for k in range(int(up.max())+1)],dtype=np.int64)
    return (pw_a[ea]*pw_z[up][None,:])%p
def matpow(T,N):
    R=np.eye(len(T),dtype=np.int64); B=T.copy()
    while N:
        if N&1: R=(R@B)%p
        B=(B@B)%p; N>>=1
    return R
def Fii(L,N):  return int(np.trace(matpow(Tmat(L,I,I),N))%p)
print("=== F(i,i) mod 65537 ; 0 means z=i is a root (multiplicity >= 1) ===")
print("   L\\N " + " ".join(f"{n:6d}" for n in range(3,17)))
t0=time.time()
for L in range(2,12):
    row=[]
    for N in range(3,17):
        if L*N>110 or (1<<L)>2048: row.append("     .")
        else:
            try: row.append(f"{Fii(L,N):6d}")
            except Exception: row.append("     ?")
    print(f"   {L:2d}  "+" ".join(row),flush=True)
print(f"   [{time.time()-t0:.0f}s]")
