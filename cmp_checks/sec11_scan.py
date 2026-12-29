# Scan of the dominant eigenvalue of T(a,-e^u) along the whole negative real axis (u>0) for every
# type of discontinuity.  The scan uses double precision.  Near a=1 the eigenvalues are very small compared
# with the entries of T, and rounding errors then look like jumps.  Every jump that survives bisection in u
# is therefore recomputed with 300 bits on both sides of the point and is reported only if it persists.
# Takes about ten minutes.
import numpy as np
from flint import acb_mat, arb, ctx
ctx.prec=300
def dom_hp(L,a,u):
    S=1<<L; a=arb(a); z=-(arb(u).exp()); ap=[a**k for k in range(2*L)]; zp=[z**k for k in range(L+1)]
    rev=[int(format(s,f'0{L}b')[::-1],2) for s in range(S)]
    v=[sum(((s>>i)^(s>>(i+1)))&1==0 for i in range(L-1)) for s in range(S)]
    el=lambda s,t: ap[L-bin(s^t).count('1')+v[t]]*zp[bin(t).count('1')]
    ev=[s for s in range(S) if s<=rev[s]]; od=[s for s in ev if s!=rev[s]]
    E=acb_mat(len(ev),len(ev),[el(s,t)+el(s,rev[t]) if t!=rev[t] else el(s,t) for s in ev for t in ev])
    O=acb_mat(len(od),len(od),[el(s,t)-el(s,rev[t]) for s in od for t in od])
    w=[complex(x) for M in (E,O) for x in M.eig(algorithm="approx")]
    l=max(w,key=abs); return complex(l.real,abs(l.imag))
def confirmed(L,a,u,h=1e-4):
    A,B=dom_hp(L,a,u-h),dom_hp(L,a,u+h)
    if abs(A-B)<.03*abs(A): return False
    # shrink the interval: a continuous function has a vanishing difference
    lo,hi=u-h,u+h
    for _ in range(12):
        m=(lo+hi)/2; x=dom_hp(L,a,m)
        if abs(x-A)<abs(x-B): lo,A=m,x
        else: hi,B=m,x
    return abs(A-B)>.03*abs(A)
def build(L):
    S=1<<L; pc=np.array([bin(s).count('1') for s in range(S)])
    h=np.array([[L-pc[s^t] for t in range(S)] for s in range(S)])
    v=np.array([sum(((s>>i)^(s>>(i+1)))&1==0 for i in range(L-1)) for s in range(S)])
    return h+v[None,:],pc[None,:]
def dom(P,L,a,u):
    E,n=P; w=np.linalg.eigvals(a**E*(-1.0)**n*np.exp(u*(n-L))); l=w[np.argmax(abs(w))]
    return complex(l.real,abs(l.imag))
def jumps(P,L,a,us):
    out=[]; v=[dom(P,L,a,u) for u in us]
    for i in range(len(us)-1):
        A,B=v[i],v[i+1]
        if abs(A-B)<.02*abs(A): continue
        lo,hi=us[i],us[i+1]
        for _ in range(34):
            m=(lo+hi)/2; x=dom(P,L,a,m)
            if abs(x-A)<abs(x-B): lo,A=m,x
            else: hi,B=m,x
        if abs(A-B)>1e-3*abs(A) and confirmed(L,a,float(lo)): out.append((round(float(lo),4),round(float(np.angle(A)),3),round(float(np.angle(B)),3)))
    return out
TH={2:2**-.5,3:.65508342,4:.8317130649,5:.76392429,6:.8794419017,7:.818687}
if __name__=="__main__":
    for L in (2,3,4,5,6,7):
        P=build(L); us=np.concatenate([np.linspace(1e-3,1.5,220 if L<7 else 120),np.linspace(1.52,8,60 if L<7 else 25)])
        for a in [TH[L]-1e-4,TH[L]+1e-4]+list(np.linspace(TH[L]+.004,.995,12 if L<7 else 5)):
            j=jumps(P,L,a,us)
            if j or a<TH[L]+2e-4: print(f'L={L} a={a:.5f}',j,flush=True)
        print(f'L={L} scan done',flush=True)
