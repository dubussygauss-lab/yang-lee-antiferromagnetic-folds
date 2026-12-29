# Odd L: thresholds.  (1) exceptional point: two leading eigenvalues in the upper half plane coincide,
# delta=(l1-l2)^2/(l1 l2)=0, two real equations for the two real unknowns (K,u).
# (2) tangency (L=3,5): the moduli of two complex pairs become equal at a single field.
import numpy as np, sys, time
from sec11_even import M
from scipy.sparse.linalg import eigs, LinearOperator
from scipy.optimize import fsolve
def top(m,a,u,k=8):
    d=a**m.eq*np.exp(u*(m.up-m.L/2))*(-1.0)**m.up/(1+a)**m.L
    if m.n<=128:
        T=np.array([m.ap(e,a,d) for e in np.eye(m.n)]).T; w=np.linalg.eigvals(T)
    else:
        w=eigs(LinearOperator((m.n,m.n),matvec=lambda v:m.ap(v.ravel(),a,d),dtype=float),k=k,ncv=48,which='LM',v0=np.random.default_rng(0).normal(size=m.n),tol=0,return_eigenvectors=False)
    return w[np.argsort(-abs(w))]
def upper(w): return [x for x in w if x.imag>1e-9*abs(x)]
def f(x,m):
    w=upper(top(m,np.exp(-2*np.exp(x[0])),np.exp(x[1]))); l1,l2=w[0],w[1]; d=(l1-l2)**2/(l1*l2); return [d.real*20,d.imag*20]
def g(m,a,u):
    w=sorted(upper(top(m,a,u))[:2],key=lambda x:np.angle(x)); return np.log(abs(w[1])/abs(w[0]))
if __name__=="__main__":
    from scipy.optimize import minimize_scalar, brentq
    for L,ab,uu,s in ((3,(.65,.66),(.55,.75),-1),(5,(.7638,.7642),(.2225,.245),1)):
        m=M(L); ext=lambda a:minimize_scalar(lambda u:s*g(m,a,u),bounds=uu,method='bounded',options=dict(xatol=1e-11))
        a=brentq(lambda a:ext(a).fun,*ab,xtol=1e-13); print(f"L={L} tangency          a={a:.6f} k_BT/|J|={-2/np.log(a):.4f} u={ext(a).x:.5f}")
    for L,K0,u0 in ((5,.13475,.2145),(7,.1006,.118),(9,.0803,.0719),(11,.0668,.0477),(13,.0572,.0337)):
        m=M(L); s,i,ok,_=fsolve(f,np.log([K0,u0]),args=(m,),full_output=True,xtol=1e-12,epsfcn=1e-9)
        K,u=np.exp(s); w=top(m,np.exp(-2*K),u); print(f"L={L} exceptional point a={np.exp(-2*K):.6f} k_BT/|J|={1/K:.4f} u={u:.5f} residual={np.abs(i['fvec']).max():.0e} leading moduli",np.round(abs(w[:5])/abs(w[0]),4),flush=True)
