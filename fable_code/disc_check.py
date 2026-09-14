from core import *
import time, sys
res = {}
for (L,N) in [(2,4),(3,4),(2,6),(4,4),(2,8),(3,6)]:
    t0=time.time()
    F,Ns,mE = F_poly(L,N); n=Ns//2
    G = G_poly(F,n)
    PF = Poly(F, z); PG = Poly(G, w)
    G2 = PG.eval(2); Gm2 = PG.eval(-2)
    degbound = (2*Ns-2)*mE
    npts = degbound + 2
    ok = True
    for k in range(1, npts+1):
        av = Integer(k)
        lhs = sp.discriminant(Poly(F.subs(a, av), z), z)
        rhs = G2.subs(a, av) * Gm2.subs(a, av) * sp.discriminant(Poly(G.subs(a, av), w), w)**2
        if lhs != rhs:
            ok = False; print('MISMATCH', (L,N), k, lhs, rhs); break
    print((L,N), 'Ns=',Ns,'|E|=',mE,'points=',npts, 'identity holds at all points:', ok, 'time', round(time.time()-t0,1)); sys.stdout.flush()
