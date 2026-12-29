# Hypotheses of the criterion (Proposition 9.7) checked by dense diagonalization along the negative real axis:
# arcs on which the dominant eigenvalues are a complex conjugate pair, the total sweep of their phase,
# and the largest ratio q of another modulus to the modulus of the pair on the arcs.
import numpy as np
def build(L):
    S=1<<L; pc=np.array([bin(s).count('1') for s in range(S)])
    h=np.array([[L-pc[s^t] for t in range(S)] for s in range(S)])
    v=np.array([sum(((s>>i)^(s>>(i+1)))&1==0 for i in range(L-1)) for s in range(S)])
    return h+v[None,:],pc[None,:]
def scan(L,a,npts,U=7.0):
    E,n=build(L); us=np.linspace(0,U,npts); rows=[]
    for u in us:
        w=np.linalg.eigvals(a**E*(-1.0)**n*np.exp(u*(n-L/2))); w=w[np.argsort(-abs(w))]; l=w[0]
        if abs(l.imag)>1e-8*abs(l):
            oth=[abs(x) for x in w[1:] if abs(x-np.conj(l))>1e-8*abs(l)]; rows.append((u,abs(np.angle(l))/np.pi,max(oth)/abs(l)))
        else: rows.append((u,-1,0))
    r=np.array(rows); arcs=[]; i=0
    while i<len(r):
        if r[i,1]<0: i+=1; continue
        j=i
        while j+1<len(r) and r[j+1,1]>=0: j+=1
        arcs.append((r[i,0],r[j,0],r[i,1],r[j,1],r[i:j+1,2].max(),bool(np.all(np.diff(r[i:j+1,1])>=0) or np.all(np.diff(r[i:j+1,1])<=0)))); i=j+1
    return arcs
def ok(u0,ph,first=True,tol=0.06):
    return min(abs(ph),abs(ph-1))<tol or (first and u0==0 and abs(ph-.5)<tol)
TH={2:2**-.5,3:.65508342,4:.8317130649,5:.76392429,6:.8794419017}
if __name__=="__main__":
    for L in (2,3,4,5,6):
        for a in (TH[L]-.02,TH[L]+.01,TH[L]+.05,.97):
            A=scan(L,a,6001 if L<6 else 2501); sw=sum(abs(round(2*x[3])/2-round(2*x[2])/2) for x in A)
            print(f'L={L} a={a:.4f} ({"below" if a<TH[L] else "above"} threshold): arcs',[(round(x[0],3),round(x[1],3),round(x[2],2),round(x[3],2)) for x in A],f'sweep/pi={sw:.1f} (needed {L/2}) q={max(x[4] for x in A):.4f} monotone={all(x[5] for x in A)}',f'| (b) q<1: {max(x[4] for x in A)<1-1e-3}  (c) end phases 0 or pi (pi/2 at u=0): {all(ok(x[0],x[2]) and ok(x[0],x[3],False) for x in A)}  (d) sweep L pi/2, given (c): {all(ok(x[0],x[2]) and ok(x[0],x[3],False) for x in A) and abs(sw-L/2)<1e-9}',flush=True)
