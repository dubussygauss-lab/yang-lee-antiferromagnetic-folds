# Jordan blocks at the thresholds (Section 9.5 and Remark 9.9), L = 2, 4, 6.
# At the threshold the transfer matrix T(a,z), z=-e^u, has a double eigenvalue. We locate u by minimizing the
# distance between the two nearest of the three largest eigenvalues and print the three smallest singular values
# of T minus the double eigenvalue, divided by the modulus of the eigenvalue. One vanishing singular value
# with the next one away from zero means a single Jordan block of size two. The values are the same at z and 1/z.
import numpy as np, itertools
from scipy.optimize import minimize_scalar
def Tmat(L,a,z):
    S=list(itertools.product([0,1],repeat=L)); T=np.zeros((len(S),len(S)))
    for i,s in enumerate(S):
        for j,t in enumerate(S):
            T[i,j]=a**(sum(s[k]==t[k] for k in range(L))+sum(t[k]==t[k+1] for k in range(L-1)))*z**sum(t)
    return T
for L,a,u0 in [(2,2**-0.5,np.log(2)/2),(4,0.8317130649,0.108778),(6,0.8794419017,0.050785)]:
    for sg in (1,-1):
        def gap(u):
            w=np.linalg.eigvals(Tmat(L,a,-np.exp(u))); w=w[np.argsort(-abs(w))][:3]
            return min(abs(w[i]-w[j]) for i in range(3) for j in range(i))
        u=minimize_scalar(gap,bounds=(sg*u0-2e-4,sg*u0+2e-4),method='bounded',options={'xatol':1e-13}).x
        T=Tmat(L,a,-np.exp(u)); w=np.linalg.eigvals(T); w=w[np.argsort(-abs(w))][:3]
        _,i,j=min((abs(w[i]-w[j]),i,j) for i in range(3) for j in range(i)); lam=((w[i]+w[j])/2).real
        s=np.linalg.svd(T-lam*np.eye(2**L),compute_uv=False)[::-1]
        print(f'L={L} a={a:.10f} u={u:+.6f} double eigenvalue {lam:+.6f}  singular values/|eigenvalue|: {s[0]/abs(lam):.1e} {s[1]/abs(lam):.4f} {s[2]/abs(lam):.4f}')
