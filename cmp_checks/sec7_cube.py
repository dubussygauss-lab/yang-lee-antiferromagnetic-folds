import sympy as sp, itertools
a,z,w,u=sp.symbols('a z w u')
L,N=2,4
sites=[(r,j) for r in range(L) for j in range(N)]
bonds=[((r,j),(r,(j+1)%N)) for r in range(L) for j in range(N)]+[((0,j),(1,j)) for j in range(N)]
F=0
for s in itertools.product((0,1),repeat=L*N):
    d=dict(zip(sites,s)); F+=a**sum(d[p]==d[q] for p,q in bonds)*z**sum(s)
F=sp.expand(F); print('F =',sp.collect(F,z))
# G
c=sp.Poly(F,z).all_coeffs()[::-1]; T=[sp.Integer(2),w]
for k in range(2,5): T.append(sp.expand(w*T[-1]-T[-2]))
G=sp.expand(c[4]+sum(c[4+k]*T[k] for k in range(1,5))); print('G =',sp.collect(sp.factor(G),w)); print(sp.Poly(G,w).all_coeffs())
print([sp.factor(x) for x in sp.Poly(G,w).all_coeffs()])
D=sp.factor(sp.discriminant(G,w)); print('disc =',D)
I2=sp.expand(sp.limit(sp.expand(F.subs(z,a**3*u)/a**12),a,0)); print('I2 =',I2, sp.Poly(I2,u).nroots(n=8)); print(sp.factor(I2))
cu=a**12+12*a**10+63*a**8+156*a**6+135*a**4+24*a**2-13; print(sp.Poly(cu,a).nroots(n=8)); print(sp.real_roots(sp.Poly(cu,a)))
import numpy as np
for av in (.3,.45,.47,.6,.9):
    r=np.roots([complex(x) for x in sp.Poly(F.subs(a,av),z).all_coeffs()]); print(av,'non-real:',sum(abs(x.imag)>1e-8*abs(x) for x in r))
# cube x L>=4 route check: I(C_4 x P_2) non-real ; L=4 N=4, a small, zeros at scale a^4
