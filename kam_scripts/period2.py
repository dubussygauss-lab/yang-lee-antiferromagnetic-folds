import numpy as np, itertools
p=65537
I=next(x for x in range(2,p) if (x*x)%p==p-1)
R2=next(x for x in range(2,p) if (x*x)%p==2)
def v2(n):
    k=0
    while n%2==0: n//=2; k+=1
    return k
def Tmod(L):
    C=np.array(list(itertools.product([1,-1],repeat=L)))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=(C==1).sum(1); inter=(C[:,None,:]==C[None,:,:]).sum(2)
    e=(inter+intra[None,:]+up[None,:]).astype(np.int64)
    pw=np.array([pow(I,k,p) for k in range(int(e.max())+1)],dtype=np.int64)
    return pw[e]%p
def s_seq(L,Nmax):
    inv=pow(pow(R2,L,p),p-2,p)
    T=Tmod(L); A=np.eye(len(T),dtype=np.int64); out=[]; f=1
    for n in range(1,Nmax+1):
        A=(A@T)%p; f=(f*inv)%p
        out.append(int((np.trace(A)%p)*f%p))
    return out
print("   L  v2(L)  period m(L)   2^(v2(L)+3)   m divisible?   zeros in one period")
for L in range(2,10):
    s=s_seq(L,600)
    m=next((c for c in range(1,300) if all(s[i]==s[i+c] for i in range(0,600-c-1))),None)
    zs=[n for n in range(1,(m or 0)+1) if s[n-1]==0]
    need=2**(v2(L)+3)
    print(f"   {L:2d}    {v2(L)}       {m:4d}        {need:4d}        {'yes' if m and m%need==0 else 'no '}        {zs if zs else '(none)'}",flush=True)
