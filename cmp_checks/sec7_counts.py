# certified number of non-real zeros in Theorem 7.4 (Arb root isolation); compiles sec7_partition.c first
from flint import fmpz_poly
import subprocess
subprocess.check_call("gcc -O3 -march=native sec7_partition.c -o f",shell=True)
for L,Ns in [(3,(4,6,8,10,12,14)),(4,(4,6,8,10,12)),(5,(4,6,8,10)),(6,(4,6,8,10)),(7,(4,6,8)),(8,(4,6)),(9,(6,))]:
  for N in Ns:
    rows=[tuple(map(int,l.split())) for l in subprocess.check_output(['./f',str(L),str(N)],text=True).split('\n') if l]
    res=[]
    for e in (4,6):
        B=10**e; E=max(A for A,_,_ in rows); co=[0]*(L*N+1)
        for A,m,c in rows: co[m]+=c*B**(E-A)
        p=fmpz_poly(co); assert p.gcd(p.derivative()).degree()==0
        rt=p.complex_roots(); lo=0;nr=0
        for z,mu in rt:
            x=float(abs(z).log().mid())/ (2.302585093*e)   # |z| ~ a^{-x}
            if 2.5<x<3.5: lo+=1; nr+= (not z.imag.contains(0))
        res.append((lo,nr))
    print(L,N,"boundary zeros on one side, certified nonreal at a=1e-4,1e-6:",res,flush=True)
