import numpy as np, time
from scipy.optimize import fsolve
from fast2 import prep
np.seterr(all='ignore')

def sector_top(L,a,z,ks,lat='square',nt=2):
    data,row,mag=prep(L,lat); A=complex(a); Z=complex(z)
    pref=A**(row/4.)*Z**(mag/4.); out={}
    for d in data:
        if d['k'] not in ks: continue
        IDX=d['IDX']; PH=d['PH']*d['MASK']
        W=A**(d['INT']/2.)*pref[d['IR']][:,None,None]*pref[IDX][None,:,:]
        M=(W*PH[None,:,:]).sum(axis=2)*np.sqrt(np.outer(d['P'],1.0/d['P'])).T
        out[d['k']]=np.sort(np.abs(np.linalg.eigvals(M)))[::-1][:nt]
    return out

def F(v,L,a,lat='square'):
    z=v[0]+1j*v[1]; s=sector_top(L,a,z,{0,L//2},lat)
    l0=s[0]; lp=s[L//2]
    return [np.log(l0[0]/l0[1]), np.log(l0[0]/lp[0])]

def solveT(L,a,z0,lat='square'):
    sol,info,ier,msg=fsolve(F,[z0.real,z0.imag],args=(L,a,lat),full_output=True,xtol=1e-13)
    z=sol[0]+1j*sol[1]; r=np.array(F(sol,L,a,lat))
    return z, float(r@r)

print("=== sanity: does the sector-resolved solver reproduce known T points? ===")
for L,a,zk in [(4,0.30,-1.420205e-02+1.422628e-03j),(6,0.30,-1.256764e-02-3.061109e-03j)]:
    z,r=solveT(L,a,zk*1.05)
    print(f"  L={L}: recovered z={z:.8e}  residual={r:.1e}   (known {zk:.6e})")

print("\n=== continuation a: 0.30 -> a*  for even L ===")
res={}
for L in [4,6,8,10]:
    t0=time.time()
    if L==4:  z0=-1.42e-02+1.42e-03j
    else:     z0=res.get(L-2,(None,-1.3e-02+3.0e-03j))[1]
    z,r=solveT(L,0.30,z0)
    if r>1e-20 or abs(z.imag)<1e-12:
        # rescue: scan seeds on the negative real axis with small imaginary part
        best=(None,1e9)
        for m in np.geomspace(1e-4,0.9,40):
            zz,rr=solveT(L,0.30,-m+0.15*m*1j)
            if rr<best[1] and abs(zz.imag)>1e-12: best=(zz,rr)
        z,r=best
    if z is None or r>1e-20: print(f"  L={L}: FAILED to seed (res {r:.1e})"); continue
    a=0.30; step=0.01; zc=z
    while step>2e-6 and a<1.3:
        z2,r2=solveT(L,a+step,zc)
        if r2<1e-20 and abs(z2.imag)>1e-12 and abs(z2-zc)<0.5*max(0.01,abs(zc)) :
            a+=step; zc=z2
        else: step/=2
    res[L]=(a,zc)
    print(f"  L={L:2d}:  a*={a:.6f}   z(a=0.30)={z:.5e}   z(a*)={zc:.5e}   [{time.time()-t0:.0f}s]")

print(f"\n  a_c = sqrt(2)-1 = {np.sqrt(2)-1:.6f}")
Ls=sorted(res); A=[res[L][0] for L in Ls]
print("  a*(L):", [(L,round(res[L][0],6)) for L in Ls])
if len(Ls)>=3:
    x=np.array([1.0/L for L in Ls]); y=np.array(A)
    for deg in [1,2]:
        c=np.polyfit(x,y,deg); print(f"  poly fit in 1/L, deg {deg}: a*(inf) = {np.polyval(c,0):.6f}")
