import numpy as np, itertools, time
from blocks import orbits, statics, Tfull
np.seterr(all='ignore')
_P={}
def prep(L,lat='square'):
    if (L,lat) in _P: return _P[(L,lat)]
    cfg,idx,reps,rot=orbits(L); row,mag,inter=statics(L,lat)
    w=np.exp(2j*np.pi/L); data=[]
    for k in range(L):
        sub=[(r,p) for (r,p) in reps if (k*p)%L==0]
        if not sub: continue
        n=len(sub); P=np.array([p for _,p in sub])
        pmax=P.max()
        IDX=np.zeros((n,pmax),dtype=int); MASK=np.zeros((n,pmax),dtype=bool); PH=np.zeros((n,pmax),dtype=complex)
        for j,(r,p) in enumerate(sub):
            for u in range(p):
                IDX[j,u]=idx[rot(r,u)]; MASK[j,u]=True; PH[j,u]=w**(-k*u)
        IR=np.array([idx[r] for r,_ in sub])
        INT=inter[np.ix_(IR,IDX.ravel())].reshape(n,n,pmax)     # inter[r_i , rot(r_j,u)]
        data.append(dict(k=k,n=n,P=P,IDX=IDX,MASK=MASK,PH=PH,IR=IR,INT=INT))
    _P[(L,lat)]=(data,row,mag); return _P[(L,lat)]

def top3(L,a,z,lat='square'):
    data,row,mag=prep(L,lat); A=complex(a); Z=complex(z)
    pref=A**(row/4.)*Z**(mag/4.)
    out=[]
    for d in data:
        n=d['n']; IDX=d['IDX']; PH=d['PH']*d['MASK']
        W = A**(d['INT']/2.) * pref[d['IR']][:,None,None] * pref[IDX][None,:,:]
        M = (W*PH[None,:,:]).sum(axis=2) * np.sqrt(d['P'][:,None]/d['P'][None,:]).T*0 \
            + (W*PH[None,:,:]).sum(axis=2)
        M = M * np.sqrt(np.outer(d['P'],1.0/d['P'])).T
        out.append(np.abs(np.linalg.eigvals(M)))
    m=np.sort(np.concatenate(out))[::-1]; return m[:3]

def sectors(L,a,z,lat='square'):
    data,row,mag=prep(L,lat); A=complex(a); Z=complex(z)
    pref=A**(row/4.)*Z**(mag/4.); rec=[]
    for d in data:
        IDX=d['IDX']; PH=d['PH']*d['MASK']
        W = A**(d['INT']/2.) * pref[d['IR']][:,None,None] * pref[IDX][None,:,:]
        M=(W*PH[None,:,:]).sum(axis=2)*np.sqrt(np.outer(d['P'],1.0/d['P'])).T
        for v in np.abs(np.linalg.eigvals(M)): rec.append((v,d['k']))
    rec.sort(reverse=True); return rec[:5]

if __name__=='__main__':
    print("=== correctness vs full diagonalisation, and timing ===")
    for L in [6,8,10]:
        a,z=0.3,-0.02+0.003j
        t0=time.time(); m=top3(L,a,z); dt=(time.time()-t0)*1000
        if L<=10:
            mf=np.sort(np.abs(np.linalg.eigvals(Tfull(L,a,z))))[::-1][:3]
            print(f"  L={L:2d}: agree={np.allclose(m,mf,rtol=1e-9)}   {dt:.1f} ms/eval")
    print("\n=== which momentum sectors host the top eigenvalues AT a T point? ===")
    for L,a,zT in [(4,0.30,-1.420205e-02+1.422628e-03j),
                   (6,0.30,-1.256764e-02-3.061109e-03j)]:
        print(f"  L={L}, a={a}, z_T={zT:.6e}")
        for v,k in sectors(L,a,zT):
            print(f"      |lambda|={v:.10g}   momentum k={k}")
