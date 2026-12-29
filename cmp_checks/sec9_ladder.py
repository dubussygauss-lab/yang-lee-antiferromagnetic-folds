# Exact checks for every identity stated in Section 9 (two chains). sympy, no floating point.
import sympy as sp
a,z,l,d=sp.symbols('a z lambda d')
S=[(0,0),(0,1),(1,0),(1,1)]       # rung states, 1 = up; order: dd, du, ud, uu
T=sp.Matrix(4,4,lambda i,j: a**(int(S[j][0]==S[j][1])+int(S[i][0]==S[j][0])+int(S[i][1]==S[j][1]))*z**(S[j][0]+S[j][1]))
mu=z*(a**2-1)
v=sp.Matrix([[0,1,-1,0]])
print("(a) v T - mu v =",sp.simplify(v*T-mu*v))
cp=sp.factor(T.charpoly(l).as_expr()); C=sp.factor(sp.cancel(cp/(l-mu)))
print("(b) charpoly/(lambda-mu) =",sp.expand(C))
print("    C(-mu) =",sp.factor(C.subs(l,-mu)))
z0=-1/a; m0=sp.simplify(mu.subs(z,z0))
print("(c) charpoly at z=-1/a :",sp.factor(cp.subs(z,z0)),"   mu(z0) =",sp.factor(m0))
# transversality: lambda_s(z) branch with lambda_s(z0)=-mu(z0)
Cz=sp.diff(C,z).subs({z:z0,l:-m0}); Cl=sp.diff(C,l).subs({z:z0,l:-m0})
ls1=-Cz/Cl; dlogr=sp.factor(sp.simplify(ls1/(-m0)*(-1)*(-1) - sp.diff(mu,z).subs(z,z0)/m0))
# r = -lambda_s/mu ; dlog r = lambda_s'/lambda_s - mu'/mu, lambda_s(z0) = -m0
dlogr=sp.factor(sp.simplify(ls1/(-m0) - sp.diff(mu,z).subs(z,z0)/m0))
print("(d) d log(-lambda_s/mu)/dz at z0 =",dlogr)
A=sp.sqrt(2)/2
Tc=T.subs({a:A,z:-1/A}); lam0=-m0.subs(a,A)
print("(e) a=1/sqrt2: rank(T - lambda0) =",(Tc-lam0*sp.eye(4)).rank(simplify=True)," multiplicity of lambda0 in charpoly:",sp.roots(sp.Poly(sp.expand(cp.subs({a:A,z:-1/A})),l))[sp.nsimplify(lam0)])
# (f) normalized rung picture: multiply T by -a at z=-1/a; down-down rung weight scaled by d
Tn=sp.simplify((-a*T).subs(z,z0)); print("(f) column weights after normalisation (dd,du,ud,uu):",[sp.factor(Tn[1,j]/a**(int(S[1][0]==S[j][0])+int(S[1][1]==S[j][1]))) for j in range(4)])
Td=sp.Matrix(Tn).as_mutable(); Td[:,0]=Td[:,0]*d
cpd=sp.factor(Td.charpoly(l).as_expr()); print("    charpoly with dd weight scaled by d:",cpd)
print("    d=0 :",sp.factor(cpd.subs(d,0)))
print("    derivative at lambda=1-a^2:",sp.factor(sp.diff(cpd,l).subs(l,1-a**2)))
Cgrp=l**3-(a**3*(1+z**2)+(1+a**2)*z)*l**2-a**2*(1-a**2)*z*((1+a**2)*z+a*(1+z**2))*l+a**2*(1-a**2)**3*z**3
print("(g) grouped C matches:",sp.expand(Cgrp-C)==0)
q=l**2+a*(1-a**2)*l-(1-a**2)**2
print("(h) charpoly at z0 = (l-mu0)(l+mu0)q :",sp.simplify(cp.subs(z,z0)-(l-m0)*(l+m0)*q)==0)
T0=sp.Matrix(Tn).as_mutable(); T0[:,0]=T0[:,0]*0
for ev in (a**2,1-a**2,-(1-a**2)):
    left=(T0.T-ev*sp.eye(4)).nullspace(); right=(T0-ev*sp.eye(4)).nullspace()
    print("(i) eigenvalue",ev," left (dd,du,ud,uu):",[sp.factor(x) for x in left[0]]," right:",[sp.factor(x) for x in right[0]])
