import numpy as np, itertools, time
from blocks import orbits, statics, Tfull
np.seterr(all='ignore')
_W={}
def momentum_basis(L):
    """returns list of (k, W_k) with W_k orthonormal columns spanning momentum sector k"""
    if L in _W: return _W[L]
    cfg,idx,reps,rot=orbits(L); w=np.exp(2j*np.pi/L); out=[]
    for k in range(L):
        sub=[(r,p) for (r,p) in reps if (k*p)%L==0]
        if not sub: continue
        Wk=np.zeros((2**L,len(sub)),dtype=complex)
        for j,(r,p) in enumerate(sub):
            for t in range(p): Wk[idx[rot(r,t)],j]=w**(-k*t)/np.sqrt(p)
        out.append((k,Wk))
    _W[L]=out; return out

def top3(L,a,z,lat='square'):
    T=Tfull(L,a,z,lat); m=[]
    for k,Wk in momentum_basis(L):
        B=Wk.conj().T@(T@Wk)
        m.append(np.abs(np.linalg.eigvals(B)))
    m=np.sort(np.concatenate(m))[::-1]
    return m[:3]

def resid(L,a,z,lat='square'):
    m=top3(L,a,z,lat)
    if m[2]<=0 or m[1]<=0: return 1e9
    return np.log(m[0]/m[1])**2+np.log(m[0]/m[2])**2

if __name__=='__main__':
    print("=== correctness + timing ===")
    for L in [6,8,10]:
        z=-0.02+0.003j; a=0.3
        t0=time.time(); m=top3(L,a,z); t1=time.time()-t0
        if L<=8:
            mf=np.sort(np.abs(np.linalg.eigvals(Tfull(L,a,z))))[::-1][:3]
            t0=time.time(); np.linalg.eigvals(Tfull(L,a,z)); t2=time.time()-t0
            print(f"  L={L:2d}: top3 block={m}  full={mf}  agree={np.allclose(m,mf)}"
                  f"   block {t1*1000:.0f}ms vs full {t2*1000:.0f}ms")
        else:
            print(f"  L={L:2d}: top3 block={m}   {t1*1000:.0f}ms")
