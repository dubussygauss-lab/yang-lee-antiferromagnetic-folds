import sympy as sp

J1, J2 = sp.symbols('J1 J2', real=True)
z, w  = sp.symbols('z w')

# George eq: s_e = sech(2J), c_e = tanh(2J)
def S(J): return sp.sech(2*J)
def C(J): return sp.tanh(2*J)

s1,c1,s2,c2 = S(J1),C(J1),S(J2),C(J2)

print("== 0. Pythagorean identity s^2+c^2 ==")
print(sp.simplify(s1**2+c1**2))

print("\n== 1. square-face coordinate X_f (George, proof of Thm 5.1: X_f = s^2/c^2) ==")
Xf = sp.simplify(s1**2/c1**2)
print("X_f =", Xf, "   ->  1/sinh^2(2J)? ", sp.simplify(Xf - 1/sp.sinh(2*J1)**2)==0)

print("\n== 2. Kasteleyn matrix, George Example 3.4 ==")
K = sp.Matrix([[c2, s2, 0, z/w],
               [s2, -c2, 1, 0],
               [0,  w,  -s1, c1],
               [1/z, 0, c1, s1]])
P = sp.simplify(sp.expand(K.det()))
P = sp.simplify(sp.expand(sp.together(P)))
print("P(z,w) =", sp.simplify(sp.expand(P)))

print("\n== 3. reproduce George's printed P, then simplify constant term ==")
S1,C1,S2,C2 = sp.symbols('s1 c1 s2 c2', positive=True)
Kg = sp.Matrix([[C2, S2, 0, z/w],[S2,-C2,1,0],[0,w,-S1,C1],[sp.Rational(1,1)/z,0,C1,S1]])
Pg = sp.expand(Kg.det())
Pg_paper = (1 + C1**2*C2**2 + C2**2*S1**2 + C1**2*S2**2 + S1**2*S2**2
            - C2*S1*w - C1*S2*z - C2*S1/w - C1*S2/z)
print("matches paper:", sp.simplify(sp.expand(Pg - Pg_paper))==0)
const = 1 + C1**2*C2**2 + C2**2*S1**2 + C1**2*S2**2 + S1**2*S2**2
print("constant term with s^2+c^2=1 :",
      sp.simplify(const.subs({S1**2: 1-C1**2, S2**2: 1-C2**2})))

print("\n== 4. THE INVOLUTION  J -> -J  (s even, c odd) ==")
print("s(-J)=s(J)?", sp.simplify(S(-J1)-S(J1))==0,
      "   c(-J)=-c(J)?", sp.simplify(C(-J1)+C(J1))==0)

P_AF = Pg.subs({C1:-C1, C2:-C2}, simultaneous=True)
P_FM_reflected = Pg.subs({z:-z, w:-w}, simultaneous=True)
print("P_AF(z,w) == P_FM(-z,-w) ?",
      sp.simplify(sp.expand(P_AF - P_FM_reflected))==0)

print("\n== 5. X-coordinates under the involution (George Example 5.3) ==")
X = {'f1': S1**2/C1**2, 'f2': S2**2/C2**2, 'f3': 1/(S1**2*S2**2),
     'a': C1*S2, 'b': 1/(C2*S1)}
for k,v in X.items():
    v2 = v.subs({C1:-C1, C2:-C2}, simultaneous=True)
    r = sp.simplify(v2/v)
    print(f"  X_{k}: multiplied by {r}")

print("\n== 6. verify George's defining equations (5.3) hold, and hold for BOTH signs ==")
sub = {S1**2: 1-C1**2, S2**2: 1-C2**2}
eqs = [ (X['f3']**2, X['f1']**-2 * X['f2']**-2 * (1+X['f1'])**2 * (1+X['f2'])**2),
        (X['a']**2,  X['f2'] * (1+X['f1'])**-1 * (1+X['f2'])**-1),
        (X['b']**2,  X['f1']**-1 * (1+X['f1']) * (1+X['f2'])) ]
for i,(L,R) in enumerate(eqs,1):
    print(f"  eq{i} holds:", sp.simplify(sp.expand(sp.simplify(L-R).subs(sub)))==0)

print("\n== 7. is the sign cocycle eps (flip the four c-edges) a coboundary on G_box? ==")
# white w1..w4 (rows), black b1..b4 (cols); edge (i,j) exists where K[i,j]!=0
edges = [(1,1,'c2'),(1,2,'s2'),(1,4,'1'),(2,1,'s2'),(2,2,'c2'),(2,3,'1'),
         (3,2,'1'),(3,3,'s1'),(3,4,'c1'),(4,1,'1'),(4,3,'c1'),(4,4,'s1')]
import itertools
found=None
for fw in itertools.product([1,-1],repeat=4):
    for fb in itertools.product([1,-1],repeat=4):
        ok=True
        for (i,j,lab) in edges:
            want = -1 if lab.startswith('c') else 1
            if fw[i-1]*fb[j-1]!=want: ok=False; break
        if ok: found=(fw,fb); break
    if found: break
print("  eps is a gauge/coboundary:", found is not None, "->",
      "nontrivial class in H^1" if found is None else found)
