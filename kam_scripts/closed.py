import numpy as np, sympy as sp, pickle
u,lam=sp.symbols('u lambda')
# sign fix: R[c,d] = W[c,d] + h[d] - h[c]  (h is cost-to-go).  h=(0,1,1,2) gives R>=0.
M=sp.Matrix([[0,u,1],[u,0,1],[u,u,1]])            # states (+-),(-+),(--); (++) unreachable
print("M(u) =");sp.pprint(M)
cp=sp.expand(sp.factor(M.charpoly(lam).as_expr())); print("\nchar poly:",cp)
data=pickle.load(open('edgeL2.pkl','rb'))
print("\n=== tr(M(u)^N) vs the DP edge polynomials ===")
for N in sorted(data):
    got=sp.expand((M**N).trace()); want=sum(data[N][m]*u**m for m in range(len(data[N])))
    print(f"  N={N:2d}: match = {sp.simplify(got-want)==0}")
print("\n=== BKW: the N->infinity root locus is the EQUIMODULAR set of eig M(u) ===")
f=sp.lambdify(u,[sp.expand(c) for c in sp.Poly(cp,lam).all_coeffs()],'numpy')
def gap(z):
    c=f(complex(z)); r=np.roots(np.array(c,dtype=complex)); m=np.sort(np.abs(r))[::-1]
    return np.log(m[0]/m[1])
xs=np.linspace(-6,14,420); ys=np.linspace(0,14,300)
X,Y=np.meshgrid(xs,ys); G=np.zeros(X.shape)
for i in range(X.shape[0]):
    for j in range(X.shape[1]): G[i,j]=gap(X[i,j]+1j*Y[i,j])
s=np.sign(G-1e-12)
print("   equimodular curve present in the scanned window:",bool(np.any(np.diff(s,axis=0)!=0) or np.any(np.diff(s,axis=1)!=0)))
print("\n   sample: gap on the negative real u axis (roots should accumulate there):")
for x in [-0.19,-0.45,-0.8,-1.5,-3.0,-10.0]:
    print(f"     u={x:7.2f}:  log|l1/l2| = {gap(x):.6f}")
print("\n   sample: gap along arg u = 0.75 pi")
for rr in [1.5,2.0,2.4142,3.0,5.0]:
    z=rr*np.exp(1j*0.75*np.pi); print(f"     |u|={rr:7.4f}:  log|l1/l2| = {gap(z):.6f}")
