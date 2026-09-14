import numpy as np, itertools
np.seterr(all='ignore')
# T = E G E ,  E = I + (t/2)R + (t^2/8)R^2 ,  G = v v^T + t B + t^2 C + O(t^3)
#   v = w^(x)L ,  B = sum_i psi_i psi_i^T ,  C = sum_{i<j} psi_ij psi_ij^T
#   (overall (cosh u)^L dropped: it scales ALL eigenvalues, T-point condition is a ratio)
# T0 = v v^T ;  T1 = B + (1/2)(R v v^T + v v^T R) ;
# T2 = C + (1/2)(RB+BR) + (1/8)(R^2 vv^T + vv^T R^2) + (1/4) R v v^T R
# first order on ker T0 :  P B P = 4 c^{L-2} * Pi   (Pi = proj onto span{phi_i}, phi_i=P psi_i)
# second order on that L-dim space:  H2 = Pi T2 Pi - (1/c^{2L}) (Pi T1 v)(v^T T1 Pi)
def kron(ops):
    K=np.array([[1.0+0j]])
    for o in ops: K=np.kron(K,o)
    return K
def kvec(vs):
    K=np.array([1.0+0j])
    for o in vs: K=np.kron(K,o)
    return K

def build(L,z):
    z=complex(z); w=np.array([z**0.25,z**-0.25]); y=np.array([z**0.25,-z**-0.25])
    c=w@w; s=w@y                       # c^2-s^2 = 4
    v=kvec([w]*L); lam0=v@v            # = c^L
    psi=[kvec([w]*i+[y]+[w]*(L-i-1)) for i in range(L)]
    phi=[p-(s/c)*v for p in psi]
    N=4*c**(L-2)
    B=sum(np.outer(p,p) for p in psi)
    C=sum(np.outer(kvec([y if m in (i,j) else w for m in range(L)]),
                   kvec([y if m in (i,j) else w for m in range(L)]))
          for i in range(L) for j in range(i+1,L))
    cfg=np.array(list(itertools.product([1,-1],repeat=L)))
    R=np.diag(np.array([sum(cc[m]*cc[(m+1)%L] for m in range(L)) for cc in cfg]).astype(complex))
    T1=B+0.5*(R@np.outer(v,v)+np.outer(v,v)@R)
    T2=C+0.5*(R@B+B@R)+0.125*(R@R@np.outer(v,v)+np.outer(v,v)@R@R)+0.25*(R@np.outer(v,v)@R)
    P=np.eye(2**L)-np.outer(v,v)/lam0
    # Pi acts as: Pi x = sum_i phi_i (phi_i . x)/N
    def Pi(x): return sum(phi[i]*(phi[i]@x)/N for i in range(L))
    T1v=Pi(T1@v); vT1=Pi(T1.T@v)          # T1 symmetric -> same
    H2=np.zeros((L,L),dtype=complex)
    for i in range(L):
        for j in range(L):
            H2[i,j]=(phi[i]@(T2@phi[j]))/N - (phi[i]@T1v)*(vT1@phi[j])/(N*lam0**2)
    return c,lam0,N,H2

print("=== is H2 circulant (translation invariance)?  and h(k) ===")
for L,z in [(4,-1.0+0.35j),(6,-1.0+0.35j),(6,-0.8+0.2j)]:
    c,lam0,N,H2=build(L,z)
    circ=max(abs(H2[i,j]-H2[0,(j-i)%L]) for i in range(L) for j in range(L))
    w_=np.exp(2j*np.pi/L)
    h=np.array([sum(H2[0,m]*w_**(k*m) for m in range(L)) for k in range(L)])
    print(f"  L={L} z={z}: circulant dev={circ:.1e}   N=4c^(L-2)={N:.5f}")
    # ordering functional: |lam_k|^2 = t^2|N|^2 + 2 t^3 Re[N conj(h_k)] + ...
    F=np.array([2*np.real(N*np.conj(hk)) for hk in h])
    for k in range(L):
        print(f"      k={k}: h={h[k]: .6f}   Re[N conj(h)]*2 = {F[k]: .6f}")
    print(f"      -> for t<0 (AF) the LARGEST |lam_k| is k={int(np.argmin(F))};"
          f"  for t>0 (FM) it is k={int(np.argmax(F))}   (L/2={L//2})")
