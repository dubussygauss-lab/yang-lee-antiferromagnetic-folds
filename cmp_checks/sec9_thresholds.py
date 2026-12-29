import mpmath as mp, itertools, time, sys
L,a0,u0=(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3])) if len(sys.argv)>3 else (4,0.8317,0.1088)
S=list(itertools.product((0,1),repeat=L)); idx={s:i for i,s in enumerate(S)}; n=len(S)
EX=[[sum(t[k]==t[k+1] for k in range(L-1))+sum(s[k]==t[k] for k in range(L)) for t in S] for s in S]
UP=[sum(t) for t in S]
sym=[];anti=[]
for s in S:
    r=s[::-1]
    if s<r: sym.append((idx[s],idx[r])); anti.append((idx[s],idx[r]))
    elif s==r: sym.append((idx[s],))
def sector(B,sign,a,z):
    # (R T E)_{kl} = sum over representatives
    m=len(B); Mx=mp.matrix(m,m)
    for k,b in enumerate(B):
        for l,c in enumerate(B):
            i=b[0]  # R picks average; T is reflection invariant so representative row suffices
            val=a**EX[i][c[0]]*z**UP[c[0]]
            if len(c)==2: val+=sign*a**EX[i][c[1]]*z**UP[c[1]]
            Mx[k,l]=val
    return Mx
def pair(a,u):
    z=-mp.exp(u)
    es=mp.eig(sector(sym,1,a,z),left=False,right=False); ea=mp.eig(sector(anti,-1,a,z),left=False,right=False)
    es=sorted(es,key=lambda x:-abs(x)); ea=sorted(ea,key=lambda x:-abs(x))
    l1,l2=es[0],es[1]; lo=ea[0]
    return mp.re((l1-l2)**2), mp.re((l1+l2)/2+lo), (l1+l2)/2, lo
for dps in (25,50):
    mp.mp.dps=dps; t0=time.time()
    x=mp.findroot(lambda A,U: pair(A,U)[:2],(mp.mpf(a0),mp.mpf(u0)),tol=mp.mpf(10)**(-dps+8))
    a0,u0=x[0],x[1]
    print(f"dps {dps}: a_c={mp.nstr(a0,dps-8)}  u_c={mp.nstr(u0,dps-8)}  [{time.time()-t0:.0f}s]",flush=True)
g1,g2,dbl,lo=pair(a0,u0); print("double root",mp.nstr(dbl,20)," opposite",mp.nstr(lo,20))
K=-mp.log(a0)/2; print("k_BT*/|J| =",mp.nstr(1/K,20),"  h_r/|J| =",mp.nstr(u0/(2*K),20))
# Jordan test: singular values of (Ts - lambda I)
Ts=sector(sym,1,a0,-mp.exp(u0)); m=Ts.rows
sv=mp.svd_r(Ts-mp.re(dbl)*mp.eye(m),compute_uv=False); sv=sorted([abs(s) for s in sv])
print("smallest singular values of T_sym - lambda:",[mp.nstr(s,5) for s in sv[:3]])
