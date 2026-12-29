# Checks for Sections 4-6: palindromic discriminant, zeros at z=+-1, Newton polygon, edge polynomials
import sympy as sp, itertools
from collections import defaultdict
a,z,w,u,y=sp.symbols('a z w u y')
def lattice(L,N):
    e=[]
    for i in range(L):
        for j in range(N):
            e.append((i*N+j,i*N+(j+1)%N))
            if i+1<L: e.append((i*N+j,(i+1)*N+j))
    return L*N,e
def coeffs(L,N):
    V,e=lattice(L,N); c=defaultdict(int)
    for s in range(1<<V):
        A=sum(1 for p,q in e if ((s>>p)^(s>>q))&1==0); c[(A,bin(s).count('1'))]+=1
    return V,len(e),c
def indep(M,N,var):
    if M==0: return sp.Integer(1)
    V,e=lattice(M,N); p=0
    for s in range(1<<V):
        if all(not((s>>p_)&(s>>q_)&1) for p_,q_ in e): p+=var**bin(s).count('1')
    return sp.expand(p)
for L,N in [(2,4),(3,4),(2,6),(4,4),(3,6)]:
    V,E,c=coeffs(L,N); n=N//2; al=(L-2)*n
    F=sum(k*a**A*z**m for (A,m),k in c.items())
    cm=[min(A for (A,m) in c if m==mm) for mm in range(V+1)]
    if L>=3: pred=[max(E-4*m,E-al-3*m,E-4*(V-m),E-al-3*(V-m)) for m in range(V+1)]
    else: pred=[max(E-3*m,E-3*(V-m)) for m in range(V+1)]
    ok_poly=all(cm[m]>=pred[m] for m in range(V+1)) and all(cm[m]==pred[m] for m in ([0,al,al+N,V-al,V] if L>=3 else [0,N,V]))
    eqrange=all(cm[m]==pred[m] for m in range(V+1))
    # edge polynomials
    if L>=3:
        e4=sp.expand(sum(k*y**m for (A,m),k in c.items() if A==E-4*m)); e3=sp.expand(sum(k*u**m for (A,m),k in c.items() if A==E-al-3*m))
        ok4= sp.expand(e4-indep(L-2,N,y))==0; ok3= sp.expand(e3-2*u**al*(1+u)**N)==0
        I=sp.Poly(indep(L-2,N,y),y); lead=(I.degree(),I.LC(),I.eval(0))
    else:
        e3=sp.expand(sum(k*u**m for (A,m),k in c.items() if A==E-3*m)); ok4='-'; ok3= sp.expand(e3-indep(2,N,u))==0; I=sp.Poly(e3,u); lead=(I.degree(),I.LC(),I.eval(0))
    # zeros at +-1
    sg=[sp.sign(((-1)**(V//2)*F).subs({z:-1,a:sp.Rational(k,20)})) for k in range(1,20)]
    # odd-subgraph formula
    tau=(1-a)/(1+a); Vv,ed=lattice(L,N); odd=defaultdict(int)
    for msk in range(1<<len(ed)) if len(ed)<=22 else []:
        deg=[0]*V
        for i,(p,q) in enumerate(ed):
            if msk>>i&1: deg[p]+=1;deg[q]+=1
        if all(d&1 for d in deg): odd[bin(msk).count('1')]+=1
    form='skip'
    if odd:
        rhs=(-1)**(V//2)*2**V*((1+a)/2)**E*sum(k*tau**b for b,k in odd.items())
        form= sp.simplify(F.subs(z,-1)-rhs)==0 and all(b%2==(V//2)%2 for b in odd)
    print(f"L={L} N={N}: hull vertices ok {ok_poly}, c_m equals piecewise formula for all m {eqrange}; slope-4 edge = indep poly {ok4}; slope-3 edge ok {ok3}; (deg,lead,const) of interior poly {lead}; (-1)^(LN/2)F(a,-1)>0 on grid {all(s==1 for s in sg)}; odd-subgraph formula {form}",flush=True)
# Lemma 4.1 on two cases at rational a
for L,N,av in [(2,4,sp.Rational(1,3)),(3,4,sp.Rational(2,5))]:
    V,E,c=coeffs(L,N); F=sp.Poly(sum(k*av**A*z**m for (A,m),k in c.items()),z); d=V//2
    # G from F: F=z^d G(z+1/z)
    co=F.all_coeffs()[::-1]; G=0; rem=sp.expand(sum(co[d+k]*(z**k+z**-k if k else 1) for k in range(d+1)))
    T=[sp.Integer(2),w]
    for k in range(2,d+1): T.append(sp.expand(w*T[-1]-T[-2]))
    G=sp.Poly(sum(co[d+k]*(T[k] if k else 1) for k in range(d+1)),w)
    lhs=sp.discriminant(F); rhs=G.eval(2)*G.eval(-2)*sp.discriminant(G)**2
    print(f"Lemma 4.1 L={L} N={N} a={av}: disc_z F == G(2)G(-2)disc_w(G)^2 : {sp.simplify(lhs-rhs)==0}")
