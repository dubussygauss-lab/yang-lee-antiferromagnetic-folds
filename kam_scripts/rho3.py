import numpy as np
from rho2 import F_general, coeffs
def rho_at(L,N,a0):
    c=coeffs(L,N,a0); r=np.roots(np.trim_zeros(c[::-1],'f'))
    rs=sorted(r,key=lambda t:t.real)
    d,z0=min(((abs(rs[i]-rs[i+1]),0.5*(rs[i]+rs[i+1])) for i in range(len(rs)-1)),key=lambda p:p[0])
    ed=[('h',i,j) for i in range(N) for j in range(L-1)]+[('v',i,j) for i in range(N) for j in range(L)]
    vals=[F_general(L,N,a0,z0,drop=e) for e in ed]
    S=sum(vals); T=sum(abs(v) for v in vals)
    orb={}
    for e,v in zip(ed,vals): orb.setdefault((e[0],e[2]),[]).append(np.mean(v))
    return d,z0,abs(S)/T,{k:np.mean(v) for k,v in orb.items()}
print("=== verify its Table 2/3 entries directly at its reported a0 ===")
cases=[(4,4,0.314375958,0.247),(4,4,0.331337191,0.325),(4,4,0.644191214,1.000),
       (5,4,0.204453759,0.152),(5,4,0.475565210,0.536),(5,4,0.670087389,1.000),
       (3,6,0.373804518,0.929),(3,8,0.398413057,0.632)]
for (L,N,a0,rho_claim) in cases:
    try:
        d,z0,rho,orb=rho_at(L,N,a0)
        tag="OK" if abs(rho-rho_claim)<0.02 else "*** DIFFERS ***"
        print(f"  ({L},{N}) a0={a0:.9f}: double-root sep={d:.1e}, z0={z0.real:.5f}, "
              f"rho_mine={rho:.4f}  rho_its={rho_claim}  {tag}")
        print(f"        per-orbit: "+", ".join(f"{k}:{v.real:+.3g}" for k,v in orb.items()),flush=True)
    except Exception as e:
        print(f"  ({L},{N}) a0={a0}: {type(e).__name__}: {e}",flush=True)
