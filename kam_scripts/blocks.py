import numpy as np, itertools
np.seterr(all='ignore')
_C={}
def orbits(L):
    if ('orb',L) in _C: return _C[('orb',L)]
    cfg=[tuple(c) for c in itertools.product([1,-1],repeat=L)]
    idx={c:i for i,c in enumerate(cfg)}
    rot=lambda c,t: c[t:]+c[:t]
    seen=set(); reps=[]
    for c in cfg:
        if c in seen: continue
        orb=[rot(c,t) for t in range(L)]
        p=min(t for t in range(1,L+1) if rot(c,t)==c)
        for o in orb: seen.add(o)
        reps.append((c,p))
    _C[('orb',L)]=(cfg,idx,reps,rot); return _C[('orb',L)]

def statics(L,lat):
    if ('st',L,lat) in _C: return _C[('st',L,lat)]
    cfg=np.array(list(itertools.product([1,-1],repeat=L)))
    row=np.array([sum(c[i]*c[(i+1)%L] for i in range(L)) for c in cfg])
    mag=cfg.sum(1); inter=cfg@cfg.T
    if lat=='tri': inter=inter+cfg@np.roll(cfg,-1,axis=1).T
    _C[('st',L,lat)]=(row,mag,inter); return _C[('st',L,lat)]

def Tfull(L,a,z,lat='square'):
    row,mag,inter=statics(L,lat); A=complex(a); Z=complex(z)
    return A**(inter/2.)*(A**(row/4.))[:,None]*(A**(row/4.))[None,:]*(Z**(mag/4.))[:,None]*(Z**(mag/4.))[None,:]

def top3_blocks(L,a,z,lat='square'):
    """momentum block-diagonalise, return the 3 largest |eigenvalue|"""
    cfg,idx,reps,rot=orbits(L); row,mag,inter=statics(L,lat)
    A=complex(a); Z=complex(z); w=np.exp(2j*np.pi/L)
    pref=A**(row/4.)*Z**(mag/4.)                      # diagonal prefactor per config
    allev=[]
    for k in range(L):
        sub=[(r,p) for (r,p) in reps if (k*p)%L==0]
        if not sub: continue
        n=len(sub); M=np.zeros((n,n),dtype=complex)
        for i,(r,p) in enumerate(sub):
            ir=idx[r]
            for j,(rp,pp) in enumerate(sub):
                s=0j
                for u in range(pp):
                    ju=idx[rot(rp,u)]
                    s+= w**(-k*u) * A**(inter[ir,ju]/2.) * pref[ir]*pref[ju]
                M[i,j]=np.sqrt(p/pp)*s
        allev.append(np.linalg.eigvals(M))
    ev=np.concatenate(allev)
    return np.sort(np.abs(ev))[::-1][:3], ev

if __name__=='__main__':
    print("=== verify: block spectrum == full spectrum ===")
    for L in [4,5,6]:
        for (a,z) in [(0.3,-0.02+0.003j),(3.0,0.5+0.8j),(0.6,-0.26+0.014j)]:
            _,evb=top3_blocks(L,a,z)
            evf=np.linalg.eigvals(Tfull(L,a,z))
            b=np.sort_complex(evb); f=np.sort_complex(evf)
            err=np.abs(b-f).max()
            print(f"  L={L} a={a} z={z}: dim {len(evb)} vs {len(evf)}, max eig diff = {err:.2e}")
