import sympy as sp, mpmath as mp, itertools, numpy as np, time
L=4
a,z,l=sp.symbols('a z lambda')
S=list(itertools.product((0,1),repeat=L)); idx={s:i for i,s in enumerate(S)}; n=len(S)
def w(i,j):
    s,t=S[i],S[j]
    return a**(sum(t[k]==t[k+1] for k in range(L-1))+sum(s[k]==t[k] for k in range(L)))*z**sum(t)
T=sp.Matrix(n,n,w)
sym=[];anti=[]
for s in S:
    r=s[::-1]
    if s<r: sym.append((idx[s],idx[r])); anti.append((idx[s],idx[r]))
    elif s==r: sym.append((idx[s],))
def sector(B,sign):
    m=len(B); E=sp.zeros(n,m); R=sp.zeros(m,n)
    for k,b in enumerate(B):
        E[b[0],k]=1; R[k,b[0]]=sp.Rational(1,len(b))
        if len(b)==2: E[b[1],k]=sign; R[k,b[1]]=sp.Rational(sign,2)
    return R*T*E
t0=time.time()
Ts=sector(sym,1); Ta=sector(anti,-1)
Ps=sp.Poly(Ts.charpoly(l).as_expr(),l); Pa=sp.Poly(Ta.charpoly(l).as_expr(),l)
print("charpolys done %.1fs, deg"%(time.time()-t0),Ps.degree(),Pa.degree())
open('P4.txt','w').write(repr((str(Ps.as_expr()),str(Pa.as_expr()))))
# identify sectors of the three eigenvalues near the critical point
av,uv=0.8314,0.1093; zv=-np.exp(uv)
fs=sp.lambdify((a,z),Ts,'numpy'); fa=sp.lambdify((a,z),Ta,'numpy')
es=np.linalg.eigvals(np.array(fs(av,zv),float)); ea=np.linalg.eigvals(np.array(fa(av,zv),float))
print("sym  top:",np.round(sorted(es,key=lambda x:-abs(x))[:4],5))
print("anti top:",np.round(sorted(ea,key=lambda x:-abs(x))[:4],5))
import sympy as sp, mpmath as mp
a,z,l=sp.symbols('a z lambda')
ps,pa=[sp.sympify(t.replace('lambda','LAM'),locals={'LAM':l,'a':a,'z':z}) for t in eval(open('P4.txt').read())]
F=[sp.lambdify((l,a,z),e,'mpmath') for e in (ps,sp.diff(ps,l),pa.subs(l,-l))]
for dps in (30,80,200):
    mp.mp.dps=dps
    x0=[mp.mpf('0.20787'),mp.mpf('0.83161'),-mp.exp(mp.mpf('0.111'))] if dps==30 else [sol[0],sol[1],sol[2]]
    sol=mp.findroot(lambda r,A,Z:[f(r,A,Z) for f in F],x0)
    print(dps,"digits: a_c =",mp.nstr(sol[1],dps-5))
r,ac,zc=sol
K=-mp.log(ac)/2
print("r =",mp.nstr(r,40)); print("z_c =",mp.nstr(zc,40)," u_c = ln|z_c| =",mp.nstr(mp.log(-zc),40))
print("k_BT*/|J| =",mp.nstr(1/K,30)," h_r/|J| =",mp.nstr(mp.log(-zc)/(2*K),30))
for name,v in [("a_c",ac),("a_c^2",ac**2),("a_c^4",ac**4),("tanh K",mp.tanh(K)),("z_c",zc),("u_c",mp.log(-zc)),("r",r)]:
    p=mp.findpoly(v,12,maxcoeff=10**6); print(f"  {name:7s} poly deg<=12 |c|<=1e6:",p)
mp.mp.dps=200; open('ac4.txt','w').write(mp.nstr(ac,190)+"\n"+mp.nstr(zc,190)+"\n"+mp.nstr(r,190))
