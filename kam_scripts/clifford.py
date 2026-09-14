import numpy as np, itertools
from per2 import Tmod
def U_of(L):
    C=np.array(list(itertools.product([1,-1],repeat=L)))
    intra=np.array([sum(1 for j in range(L-1) if c[j]==c[j+1]) for c in C])
    up=(C==1).sum(1); inter=(C[:,None,:]==C[None,:,:]).sum(2)
    return ((1j)**(inter+intra[None,:]+up[None,:]))/2**(L/2)
X=np.array([[0,1],[1,0]],dtype=complex); Z=np.array([[1,0],[0,-1]],dtype=complex)
Ig=np.eye(2,dtype=complex)
def kron(ops):
    M=np.array([[1]],dtype=complex)
    for o in ops: M=np.kron(M,o)
    return M
def is_pauli(M,L,tol=1e-8):
    n=1<<L
    for bits in itertools.product([0,1],repeat=2*L):
        ops=[]
        for j in range(L):
            o=Ig
            if bits[j]: o=o@X
            if bits[L+j]: o=o@Z
            ops.append(o)
        Pm=kron(ops)
        # M = phase * Pm ?
        idx=np.argmax(np.abs(Pm))
        ph=M.flat[idx]/Pm.flat[idx] if abs(Pm.flat[idx])>0.5 else None
        if ph is not None and np.max(np.abs(M-ph*Pm))<tol: return True,ph
    return False,None
print("=== is U a Clifford unitary?  (does U P U^dag stay Pauli up to phase) ===")
for L in [2,3,4]:
    U=U_of(L); ok=True; phs=[]
    for j in range(L):
        for P0 in [X,Z]:
            ops=[Ig]*L; ops[j]=P0
            P=kron(ops); M=U@P@U.conj().T
            good,ph=is_pauli(M,L)
            ok&=good
            if good: phs.append(np.round(ph,6))
    print(f"  L={L}: all 2L generators map to Paulis: {ok};  phases seen: {list(set(map(str,phs)))[:6]}")
print("\n=== order of U (smallest k with U^k = phase * I) ===")
for L in range(2,8):
    U=U_of(L); M=np.eye(1<<L,dtype=complex); 
    for k in range(1,400):
        M=M@U
        d=M[0,0]
        if abs(d)>1e-9 and np.max(np.abs(M-d*np.eye(1<<L)))<1e-7:
            print(f"  L={L}: U^{k} = ({d:.6f}) I     |phase| arg/pi = {np.angle(d)/np.pi:.6f}")
            break
    else: print(f"  L={L}: no k<=400 with U^k proportional to I")
