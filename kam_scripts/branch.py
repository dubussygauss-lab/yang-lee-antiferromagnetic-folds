import numpy as np, time
from scipy.optimize import fsolve
from fast2 import prep
np.seterr(all='ignore')

def f12(L,a,z,lat='square'):
    """f1 = log|lam1/lam2| within k=0 ;  f2 = log|lam1^{k=0}/lam1^{k=L/2}|"""
    data,row,mag=prep(L,lat); A=complex(a); Z=complex(z)
    pref=A**(row/4.)*Z**(mag/4.); v={}
    for d in data:
        if d['k'] not in (0,L//2): continue
        IDX=d['IDX']; PH=d['PH']*d['MASK']
        W=A**(d['INT']/2.)*pref[d['IR']][:,None,None]*pref[IDX][None,:,:]
        M=(W*PH[None,:,:]).sum(axis=2)*np.sqrt(np.outer(d['P'],1.0/d['P'])).T
        v[d['k']]=np.sort(np.abs(np.linalg.eigvals(M)))[::-1]
    a0=v[0]; ap=v[L//2]
    return np.log(a0[0]/a0[1]), np.log(a0[0]/ap[0])

def scan(L,a,X=8.0,nx=170,ny=90,lat='square'):
    x=np.linspace(-X,-1e-3,nx); y=np.linspace(1e-3,np.pi-1e-3,ny)
    F1=np.zeros((ny,nx)); F2=np.zeros((ny,nx))
    for i,yy in enumerate(y):
        for j,xx in enumerate(x):
            F1[i,j],F2[i,j]=f12(L,a,np.exp(xx+1j*yy),lat)
    return x,y,F1,F2

def intersections(L,a,x,y,F1,F2,lat='square'):
    s1=np.sign(F1); s2=np.sign(F2); hits=[]
    for i in range(len(y)-1):
        for j in range(len(x)-1):
            b1=s1[i:i+2,j:j+2]; b2=s2[i:i+2,j:j+2]
            if b1.min()<0<b1.max() and b2.min()<0<b2.max():
                z0=np.exp(x[j]+1j*y[i])
                sol,inf,ier,msg=fsolve(lambda v: f12(L,a,v[0]+1j*v[1],lat),
                                       [z0.real,z0.imag],full_output=True,xtol=1e-13)
                z=sol[0]+1j*sol[1]; r=np.array(f12(L,a,z,lat)); r=float(r@r)
                if r<1e-20 and abs(z)<1.0001 and abs(z.imag)>1e-10:
                    if not any(abs(z-w)<1e-6*max(1,abs(z)) for w in hits): hits.append(z)
    return hits

print("=== global branch scan in the quarter-plane |z|<=1, 0<arg z<pi ===")
print("    T point = intersection of {|l1^0|=|l2^0|} and {|l1^0|=|l1^pi|}\n")
for L in [4,6]:
    print(f"  --- L={L} ---")
    prev=None
    for a in [0.98,0.95,0.90,0.85,0.80,0.75,0.70,0.60,0.50,0.40,0.30]:
        t0=time.time(); x,y,F1,F2=scan(L,a)
        h=intersections(L,a,x,y,F1,F2)
        h=sorted(h,key=lambda w:-abs(w))
        rep=", ".join(f"{w:.4e}" for w in h[:3])
        print(f"    a={a:5.2f}: {len(h):2d} T point(s)   {rep}   [{time.time()-t0:.0f}s]")
