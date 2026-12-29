# Checks for Section 10.4 (limiting distribution of the zeros).
# (1) For z>0 the eigenvalues of T(z) are real (Lemma 10.6), L=2..5.
# (2) Two chains below T*: the number of non-real zeros of F_N, obtained from the sign changes of F_N
#     on the negative real axis, divided by N, against the prediction 2(1-phi_c/pi) of Proposition 10.7,
#     where phi_c is the phase of the complex pair at the field where its modulus equals the eigenvalue p.
import numpy as np
from sec11_scan import build
rng=np.random.default_rng(1)
for L in (2,3,4,5):
    E,n=build(L); worst=0
    for _ in range(40):
        a=rng.uniform(.05,.95); z=np.exp(rng.uniform(-3,3))
        w=np.linalg.eigvals(a**E*z**n); worst=max(worst,np.max(abs(w.imag))/np.max(abs(w)))
    print(f'L={L}: largest |Im|/|lambda| for z>0: {worst:.1e}')
E,n=build(2)
def eig(a,u): return np.linalg.eigvals(a**E*(-1.0)**n*np.exp(u*(n-2)))
def F(a,u,N):
    w=eig(a,u); return float(np.sum((w/np.max(abs(w)))**N).real)
def domphase(a,u):
    w=eig(a,u); i=np.argmax(abs(w)); return abs(np.angle(w[i])) if abs(w[i].imag)>1e-10*abs(w[i]) else None
for a in (0.5,0.6,0.68):
    us=np.linspace(1e-6,12,400001)
    g=us[::400]; k=next(i for i,u in enumerate(g) if domphase(a,u) is not None)
    lo,hi=g[k-1],g[k]
    for _ in range(50):
        m=(lo+hi)/2
        if domphase(a,m) is None: lo=m
        else: hi=m
    pred=2*(1-domphase(a,hi)/np.pi)          # the phase falls from this value to 0 on the rest of the interval
    out=[]
    for N in (40,80,160,320):
        s=np.sign([F(a,u,N) for u in us]); real=2*int(np.sum(s[1:]!=s[:-1]))
        out.append((N,(2*N-real)/N))
    print(f'a={a}: non-real zeros / N =',[(N,round(x,3)) for N,x in out],f' predicted limit {pred:.3f}',flush=True)
