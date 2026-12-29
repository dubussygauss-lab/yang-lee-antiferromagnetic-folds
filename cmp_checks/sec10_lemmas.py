import numpy as np, itertools
from functools import reduce
np.set_printoptions(precision=6,suppress=True,linewidth=150)
I2=np.eye(2);X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1]);
def op(L,j,A): return reduce(np.kron,[A if i==j else I2 for i in range(L)])
def expm_h(A):
    w,v=np.linalg.eigh(A); return (v*np.exp(w))@v.conj().T
def build(L,K):
    a=np.exp(-2*K); Ks=np.arctanh(a)
    Xs=[op(L,j,X) for j in range(L)]; Zs=[op(L,j,Z) for j in range(L)]
    PX=reduce(np.matmul,Xs); PZ=reduce(np.matmul,Zs)
    D=expm_h(0.5*Ks*sum(Xs)); B=expm_h(-K*sum(Zs[j]@Zs[j+1] for j in range(L-1)))
    H1=PX@D@B@D; Hm=PX@D@B@PZ@D
    xs=[];ys=[]
    for j in range(L):
        s=reduce(np.matmul,Xs[:j],np.eye(2**L)); x=s@Zs[j]; xs.append(x); ys.append(1j*Xs[j]@x)
    return a,Ks,Xs,Zs,PX,PZ,D,B,H1,Hm,xs,ys
def Tmat(L,a,z):
    S=list(itertools.product([0,1],repeat=L)); T=np.zeros((2**L,2**L),complex)
    for i,s in enumerate(S):
        for j,t in enumerate(S):
            T[i,j]=a**(sum(s[k]==t[k] for k in range(L))+sum(t[k]==t[k+1] for k in range(L-1)))*z**sum(t)
    return T
for L,K in [(4,0.3),(6,0.3),(6,0.5),(8,0.25),(8,0.4),(10,0.3)]:
    a,Ks,Xs,Zs,PX,PZ,D,B,H1,Hm,xs,ys=build(L,K)
    S_,C_,tau=np.sinh(2*K),np.cosh(2*K),np.tanh(K)
    out=[f"L={L} K={K}"]
    if L<=6:
        for z,H in [(1,H1),(-1,Hm)]:
            t=np.sort(abs(np.linalg.eigvals(Tmat(L,a,z))))[::-1]; h=np.sort(abs(np.linalg.eigvals(H)))[::-1]
            out.append(f"simil z={z}: {np.max(abs(t/t[0]-h/h[0])):.1e}")
    out.append(f"herm: {np.max(abs(Hm-Hm.T)):.1e}")
    h1=np.sort(abs(np.linalg.eigvalsh(H1)))[::-1]; out.append(f"gap z=1: log ratio {np.log(h1[0]/h1[1]):.4f} >= m={2*(Ks-K):.4f}")
    w,v=np.linalg.eigh(Hm); o=np.argsort(-abs(w)); w=w[o]
    e0=np.log(abs(w[0]/w[1])); out.append(f"z=-1 top: signs {np.sign(w[0]):+.0f}{np.sign(w[1]):+.0f} e0={e0:.3e} bound={np.sqrt(2*tau*C_/(np.exp(2*K*L)-1)):.3e} third: -log={np.log(abs(w[0]/w[2])):.4f} (K={K})")
    G=xs+ys; Hi=np.linalg.inv(Hm); M=np.array([[np.trace(G[b]@Hm@G[a_]@Hi)/2**L for a_ in range(2*L)] for b in range(2*L)])
    lam=np.linalg.eigvals(M); assert np.max(abs(lam.imag))<1e-8; lam=np.sort(lam.real)
    es=np.sort(abs(np.log(abs(lam))))[::2]; out.append(f"energies {es}  count<K: {np.sum(es<K)}")
    res=[]
    for l in lam:
        eps=-np.sign(l); e=abs(np.log(abs(l))); k=np.arcsin(np.sqrt(complex(np.sinh(e)**2-S_**2)))
        V=-4*S_*np.cosh(e)**2-4*eps*C_*(C_-1)*np.cosh(e)+4*C_*S_+2*tau
        lhs=V*np.sin(L*k); rhs=2*tau*np.sin((L-2)*k); res.append(abs(lhs-rhs)/(abs(lhs)+abs(rhs)+1e-300))
    out.append(f"secular eq max rel residual {max(res):.1e}; simple: min gap {np.min(np.diff(lam)):.2e}")
    # control: wrong sign of eps should fail
    res2=[]
    for l in lam:
        eps=np.sign(l); e=abs(np.log(abs(l))); k=np.arcsin(np.sqrt(complex(np.sinh(e)**2-S_**2)))
        V=-4*S_*np.cosh(e)**2-4*eps*C_*(C_-1)*np.cosh(e)+4*C_*S_+2*tau
        lhs=V*np.sin(L*k); rhs=2*tau*np.sin((L-2)*k); res2.append(abs(lhs-rhs)/(abs(lhs)+abs(rhs)))
    out.append(f"(control, wrong sign: {max(res2):.1e})")
    print('\n  '.join(out))
print("---- odd L")
for L,K in [(3,0.3),(5,0.3),(5,0.6),(7,0.3),(9,0.25)]:
    a,Ks,Xs,Zs,PX,PZ,D,B,H1,Hm,xs,ys=build(L,K); tau=np.tanh(K)
    p=np.zeros(L+1)
    for j in range(1,L+1): p[j]=a**(j-1) if j%2 else -tau*a**(j-1)
    p/=np.linalg.norm(p[1:])
    gx=sum(p[j]*xs[j-1] for j in range(1,L+1)); gy=sum(p[L+1-j]*ys[j-1] for j in range(1,L+1))
    n=np.linalg.norm(Hm,2)
    w,v=np.linalg.eig(Hm); o=np.argsort(-abs(w)); w=w[o]; v=v[:,o]
    # V = span of top two
    Q,_=np.linalg.qr(v[:,:2]); Pi=Q@Q.conj().T
    Ys=[1j*Xs[j]@Zs[j] for j in range(L)]
    gyV=Q.conj().T@gy@Q
    b=[np.trace(Q.conj().T@Ys[j]@Q@gyV).real/2 for j in range(L)]
    offd=max(np.linalg.norm(Q.conj().T@Ys[j]@Q-b[j]*gyV) for j in range(L))
    bound=[min(a**(L-j),a**(j-1))/(1-a) for j in range(1,L+1)]
    # slope of phi at theta->0 numerically from T(-e^{i theta})
    th=1e-4; ev=np.sort(abs(np.linalg.eigvals(Tmat(L,a,-np.exp(1j*th)))))[::-1] if L<=7 else None
    slope=np.log(ev[0]/ev[1])/th if ev is not None else float('nan')
    pred=np.sinh(Ks)*abs(sum(b))
    m=2*(Ks-K)
    print(f"L={L} K={K}: antiherm {np.max(abs(Hm+Hm.T)):.1e} | gxH+Hgx {np.linalg.norm(gx@Hm+Hm@gx,2)/n:.1e} gyH-Hgy {np.linalg.norm(gy@Hm-Hm@gy,2)/n:.1e} | top moduli equal {abs(abs(w[0])-abs(w[1]))/abs(w[0]):.1e}, third ratio {abs(w[2]/w[0]):.4f} | PiYPi=b*gy resid {offd:.1e} | |b|<=bound: {all(abs(bj)<=bd+1e-12 for bj,bd in zip(b,bound))} max|b|/bound {max(abs(bj)/bd for bj,bd in zip(b,bound)):.3f} | slope num {'(L<=7 only)' if slope!=slope else format(slope,'.6e')} formula {pred:.6e} | rhs bound {2*np.sinh(Ks)/(1-a)**2*np.exp(-K*(L-1)):.3e}")
