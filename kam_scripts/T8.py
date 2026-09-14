import numpy as np, mpmath as mp, time
mp.mp.dps=200
def states(w): return [s for s in range(1<<w) if (s&(s<<1))==0]
def indep_poly(w,N):
    """exact integer coefficients of I(cylinder_{w x N}; u) = tr(M(u)^N)"""
    st=states(w); n=len(st)
    M=[[None]*n for _ in range(n)]
    for i,s in enumerate(st):
        for j,t in enumerate(st):
            if s&t: M[i,j] if False else None; M[i][j]=[0]
            else:
                k=bin(t).count('1'); p=[0]*(k+1); p[k]=1; M[i][j]=p
    def mul(A,B):
        C=[[[0] for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for k in range(n):
                a=A[i][k]
                if len(a)==1 and a[0]==0: continue
                for j in range(n):
                    b=B[k][j]
                    if len(b)==1 and b[0]==0: continue
                    c=[0]*(len(a)+len(b)-1)
                    for p,x in enumerate(a):
                        if x:
                            for q,y in enumerate(b): c[p+q]+=x*y
                    old=C[i][j]; m=max(len(old),len(c)); r=[0]*m
                    for p,x in enumerate(old): r[p]+=x
                    for p,x in enumerate(c): r[p]+=x
                    C[i][j]=r
        return C
    R=[[([1] if i==j else [0]) for j in range(n)] for i in range(n)]
    P=[row[:] for row in M]; e=N
    while e:
        if e&1: R=mul(R,P)
        P=mul(P,P); e>>=1
    tot=[0]
    for i in range(n):
        d=R[i][i]; m=max(len(tot),len(d)); r=[0]*m
        for p,x in enumerate(tot): r[p]+=x
        for p,x in enumerate(d): r[p]+=x
        tot=r
    while len(tot)>1 and tot[-1]==0: tot.pop()
    return tot
def nonreal(coeffs):
    c=[mp.mpf(int(x)) for x in coeffs[::-1]]
    r=mp.polyroots(c,maxsteps=3000,extraprec=6000)
    return sum(1 for x in r if abs(mp.im(x))>mp.mpf(10)**(-50)*max(abs(x),1)), len(r)
print("TABLE T8 -- non-real roots of I(interior (L-2)xN cylinder ; u)")
print("   (claw-free iff L<=3 ; Chudnovsky-Seymour forces real roots there)\n")
print("   L  w=L-2  clawfree |   N=4      N=6      N=8      N=10")
for L in range(3,9):
    w=L-2; row=[]
    for N in [4,6,8,10]:
        try:
            c=indep_poly(w,N); nr,d=nonreal(c); row.append(f"{nr}/{d}")
        except Exception as e: row.append(type(e).__name__[:7])
    cf='yes' if w<=1 else 'no '
    print(f"   {L}    {w}      {cf}    |  "+"  ".join(f"{x:>7s}" for x in row),flush=True)
