# threshold for even L: double root in reflection-even sector = -(dominant root of odd sector). matrix-free.
import numpy as np, sys, time
from scipy.sparse.linalg import eigs, LinearOperator
from scipy.optimize import fsolve
class M:
    def __init__(s,L):
        s.L=L; n=1<<L; i=np.arange(n)
        b=((i[:,None]>>np.arange(L))&1); s.up=b.sum(1); s.eq=(b[:,1:]==b[:,:-1]).sum(1)
        s.rev=(b*(1<<np.arange(L)[::-1])).sum(1); s.n=n
    def ap(s,v,a,d):
        v=(d*v).reshape((2,)*s.L)
        for k in range(s.L):
            v=np.moveaxis(v,k,0); v=np.stack([a*v[0]+v[1],v[0]+a*v[1]]); v=np.moveaxis(v,0,k)
        return v.reshape(-1)
    def top(s,a,u,par,k):
        d=a**s.eq*np.exp(u*(s.up-s.L/2))*(-1.0)**s.up/(1+a)**s.L*1.0
        P=lambda v:(v+par*v[s.rev])/2
        op=LinearOperator((s.n,s.n),matvec=lambda v:P(s.ap(P(v.ravel()),a,d)),dtype=float)
        v0=P(np.random.default_rng(0).normal(size=s.n))
        w=eigs(op,k=k,ncv=max(24,4*k),which='LM',v0=v0,tol=0,return_eigenvectors=False)
        return w[np.argsort(-abs(w))]
    def F(s,x):
        K,u=np.exp(x[0]),np.exp(x[1]); a=np.exp(-2*K)
        e=s.top(a,u,1,3); o=s.top(a,u,-1,2)
        l1,l2=e[0],e[1]; r=abs(o[0])
        return [np.real((l1-l2)**2)/r**2*20, (np.real(l1+l2)/2+np.real(o[0]))/r*20]
if __name__=="__main__":
    x=np.log([0.0921,0.1088]); res=[]
    for L in range(4,(int(sys.argv[1]) if len(sys.argv)>1 else 14)+1,2):
        t=time.time(); m=M(L)
        if len(res)>=2: x=2*res[-1]-res[-2] if False else res[-1]+(res[-1]-res[-2])*np.log(L/(L-2))/np.log((L-2)/(L-4))
        elif len(res)==1: x=np.log([0.385/6,0.0508])
        sol,info,ok,msg=fsolve(m.F,x,full_output=True,xtol=1e-10,epsfcn=1e-10); res.append(sol)
        K,u=np.exp(sol); line=f"L={L} ok={ok} a_c={np.exp(-2*K):.8f} T*/J={1/K:.5f} KL={K*L:.6f} u_c={u:.8f} uL^2={u*L**2:.5f} uL^2.25={u*L**2.25:.5f}"
        if len(res)>1: line+=f"  local exps: K {-(res[-1]-res[-2])[0]/np.log(L/(L-2)):.4f}, u {-(res[-1]-res[-2])[1]/np.log(L/(L-2)):.4f}"
        print(line,f"[{time.time()-t:.0f}s] resid={np.abs(info['fvec']).max():.1e}",flush=True)
