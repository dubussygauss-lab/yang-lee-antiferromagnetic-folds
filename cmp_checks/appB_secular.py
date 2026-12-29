import sympy as sp
lam,S,al,b0=sp.symbols('lambda S alpha b',positive=True)
C=sp.sqrt(1+S**2); c=C/S; s=1/S; tau=(C-1)/S
def step(j,b,a):   # (b_{j-1},alpha_j) -> (b_j,alpha_{j+1})
    sg=(-1)**(j-1)
    bj=(sg*(C*a-S*b)-lam*c*a)/(lam*s)
    an=(C*bj-(-sg)*lam*(c*bj+s*a))/S
    return bj,an
def mat(j):
    r1=step(j,1,0); r2=step(j,0,1)
    return sp.Matrix([[r1[0],r2[0]],[r1[1],r2[1]]])
M=sp.simplify(mat(2)*mat(1))
print('det',sp.simplify(M.det()),' tr - (4S^2+4-l^2-l^-2):',sp.simplify(M.trace()-(4*S**2+4-lam**2-lam**-2)))
print('M2 M1 == M4 M3:',sp.simplify(mat(4)*mat(3)-M)==sp.zeros(2,2))
s0=sp.Matrix([tau,1]); l=sp.Matrix([[-tau,1]])
W=sp.simplify((l*M*s0)[0]); print('l.s0 =',sp.simplify((l*s0)[0]-(1-tau**2)))
# (B.9) exactly: S=2p/(1-p^2), C=(1+p^2)/(1-p^2), tau=p, lambda=eps*t^(+-1), cosh e=(t+1/t)/2
p,t=sp.symbols('p t',positive=True)
Sp=2*p/(1-p**2); Cp=(1+p**2)/(1-p**2); ch=(t+1/t)/2
Mq=sp.Matrix([[Cp**2*(Sp+lam)**2-Sp**4, Cp*(lam**3+Sp*lam**2-(2*Sp**2+1)*lam-Sp)],[-Cp*(lam**3+Sp*lam**2-(2*Sp**2+1)*lam-Sp), -lam**4+3*Cp**2*lam**2-2*Sp*Cp**2*lam-Cp**2]])/lam**2
Wq=(sp.Matrix([[-p,1]])*Mq*sp.Matrix([p,1]))[0]
for eps in (1,-1):
  V=-4*Sp*ch**2-4*eps*Cp*(Cp-1)*ch+4*Cp*Sp+2*p
  for sgn in (1,-1):
    d=sp.simplify(Wq.subs(lam,eps*t**sgn)*2*p-(1-p**2)*V)
    print('(B.9) eps',eps,'sign',sgn,'difference:',d,d==0)
print('M =',sp.simplify(M))
m=lam**3+S*lam**2-(2*S**2+1)*lam-S
Mp=sp.Matrix([[C**2*(S+lam)**2-S**4, C*m],[-C*m, -lam**4+3*C**2*lam**2-2*S*C**2*lam-C**2]])/lam**2
print('printed M equals derived M:',sp.simplify(Mp-M)==sp.zeros(2,2))
