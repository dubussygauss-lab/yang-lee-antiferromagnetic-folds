import numpy as np, itertools
p=65537
def sqrtmod(p,x):
    for t in range(2,p):
        if (t*t)%p==x%p: return t
def Tmod(L,I):
    C=np.array(list(itertools.product([1,-1],repeat=L)))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=(C==1).sum(1); inter=(C[:,None,:]==C[None,:,:]).sum(2)
    e=(inter+intra[None,:]+up[None,:]).astype(np.int64)
    pw=np.array([pow(I,k,p) for k in range(int(e.max())+1)],dtype=np.int64)
    return pw[e]%p
def v2(n):
    k=0
    while n%2==0: n//=2; k+=1
    return k
I=sqrtmod(p,p-1); R2=sqrtmod(p,2)
out=[]
for L in range(2,10):
    T=Tmod(L,I); A=np.eye(len(T),dtype=np.int64)
    inv=pow(pow(R2,L,p),p-2,p); f=1; s=[]
    for n in range(1,601):
        A=(A@T)%p; f=(f*inv)%p
        s.append(int((np.trace(A)%p)*f%p))
    m=None
    for c in range(1,301):
        if all(s[i]==s[i+c] for i in range(0,600-c)): m=c; break
    zs=[n for n in range(1,(m or 1)+1) if s[n-1]==0]
    need=2**(v2(L)+3)
    out.append((L,v2(L),m,zs,need))
print("   L  v2(L)   period m(L)   2^(v2(L)+3)   m / 2^(v2+3)   zeros in one period")
for L,k,m,zs,need in out:
    print(f"   {L:2d}    {k}        {m:4d}          {need:4d}         {m/need:6.3f}       {zs if zs else '(none)'}")
print("\n   check: zeros in a period == {n<=m : v2(n)=v2(L)+2} when 3|L ?")
for L,k,m,zs,need in out:
    pred=[n for n in range(1,m+1) if L%3==0 and v2(n)==k+2]
    print(f"   L={L}: {'MATCH' if zs==pred else '*** DIFFER ***'}   predicted {pred if pred else '(none)'}")
