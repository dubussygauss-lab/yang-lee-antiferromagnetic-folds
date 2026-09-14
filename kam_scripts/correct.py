import numpy as np, itertools, sympy as sp, pickle
u=sp.Symbol('u')
from dp import cm_Nm2
def indep_poly(L,N):
    """independence polynomial of the L x N cylinder (free in L, periodic in N)"""
    st=[s for s in range(1<<L) if (s&(s<<1))==0]
    n=len(st); M=sp.zeros(n,n)
    for i,s in enumerate(st):
        for j,t in enumerate(st):
            if s&t: continue
            M[i,j]=u**bin(t).count('1')
    return sp.expand((M**N).trace())
print("=== CORRECTION check ===")
print("A) slope-3 edge for L>=3 : is it 2(1+u)^N ?")
for L,N in [(3,4),(3,6),(4,4),(4,6),(5,4),(5,6)]:
    c,Nn=cm_Nm2(L,N); Nb=(L-1)*N+L*N; Ns=L*N
    al=max(m for m in range(len(c)) if int(c[m])==Nb-4*m)
    co=[int(Nn[m]) for m in range(al,Ns//2+1)]
    p=sum(co[k]*u**k for k in range(len(co)))
    print(f"   L={L} N={N}: edge coeffs {co}   == 2(1+u)^{N}? {sp.simplify(p-2*(1+u)**N)==0}")
print("\nB) L=2 : the single edge is the independence polynomial of the 2xN cylinder")
for N in [4,6,8]:
    c,Nn=cm_Nm2(2,N); Ns=2*N
    co=[int(Nn[m]) for m in range(0,Ns//2+1)]
    p=sum(co[k]*u**k for k in range(len(co)))
    ip=indep_poly(2,N)
    print(f"   N={N}: edge {co}    matches independence polynomial? {sp.simplify(p-ip)==0}")
print("\nC) so where do the non-real roots come from?")
for L,N in [(2,4),(2,6),(3,6),(4,6),(5,6),(6,6)]:
    c,Nn=cm_Nm2(L,N); Nb=(L-1)*N+L*N; Ns=L*N
    al=max(m for m in range(len(c)) if int(c[m])==Nb-4*m)
    s4=[float(Nn[m]) for m in range(0,al+1)]
    if len(s4)>1:
        r=np.roots(np.array(s4[::-1]))
        bad=int(np.sum(np.abs(r.imag)>1e-6*np.maximum(np.abs(r),1)))
        print(f"   L={L} N={N}: slope-4 edge (interior indep poly) deg {len(s4)-1}, non-real roots {bad}")
    else:
        print(f"   L={L} N={N}: no slope-4 edge (interior empty)")
