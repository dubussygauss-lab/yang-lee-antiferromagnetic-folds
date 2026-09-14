import sympy as sp
a,zz,lam=sp.symbols('a z lambda')
# L=2 symmetric sector:  Tsym = diag(a,z,a z^2) H
H=sp.Matrix([[a**2, sp.sqrt(2)*a, 1],[sp.sqrt(2)*a, a**2+1, sp.sqrt(2)*a],[1, sp.sqrt(2)*a, a**2]])
D=sp.diag(a, zz, a*zz**2)
T=sp.expand(D*H)
P=sp.expand(sp.simplify(T.charpoly(lam).as_expr()))
print("char poly P(lambda) =")
print(sp.factor(sp.collect(P,lam)))
lamR=zz*(a**2-1)
print("\n det Tsym =",sp.factor(sp.simplify(T.det())),"   a^2 lamR^3 =",sp.factor(a**2*lamR**3))
print(" tr Tsym  =",sp.factor(sp.simplify(T.trace())))
# equimodular curve: lambda3 = a^2 lamR  is a root of P
E=sp.expand(sp.simplify(P.subs(lam, a**2*lamR)))
E=sp.factor(sp.numer(sp.together(E)))
print("\n equimodular curve  P(a^2 lamR) = 0 :")
print(" ",E)
