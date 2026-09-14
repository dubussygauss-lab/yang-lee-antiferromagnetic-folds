from core import *
import time
rows=[]
for (L,N) in [(2,4),(3,4),(2,6),(4,4),(2,8),(3,6),(5,4),(4,6)]:
    t0=time.time()
    tab,Ns,mE = coeff_table(L,N); n=Ns//2
    G2 = sp.expand(sum(Integer(int(tab[A_].sum()))*a**A_ for A_ in range(mE+1)))
    Gm2 = sp.expand(sum(Integer(int(sum(tab[A_,m_]*(-1)**(m_-n) for m_ in range(Ns+1))))*a**A_ for A_ in range(mE+1)))
    P2=Poly(G2,a); Pm2=Poly(Gm2,a)
    def mult(P,r):
        k=0
        while P.eval(r)==0: P=Poly(sp.quo(P.as_expr(), a-r),a); k+=1
        return k
    m_plus2 = mult(P2,-1); m_min1 = mult(Pm2,1); m_plus = mult(Pm2,-1)
    rr2=[sp.N(r,10) for r in P2.real_roots()]; rrm=[sp.N(r,10) for r in Pm2.real_roots()]
    # positivity on (0,1) and (1,inf) numerically at grid
    grid=[Rational(k,50) for k in range(1,50)]+[Rational(50+k,10) for k in range(0,60)]
    pos2 = all(P2.eval(g)>0 for g in grid); posm = all(Pm2.eval(g)>0 for g in grid if g!=1)
    signm_big = sp.sign(Pm2.eval(Rational(3)))
    pal = sp.expand(Gm2 - (-1)**n * a**mE * Gm2.subs(a,1/a))==0
    fac=[(sp.degree(f,a),e) for f,e in sp.factor_list(Gm2)[1]]
    rows.append((L,N,Ns,mE,m_plus2,set(rr2),m_min1,m_plus,set(rrm),pos2,posm,(-1)**n,signm_big,pal,fac))
    print((L,N),'Ns',Ns,'|E|',mE,'| G(a,2): mult(a+1)=%d (N=%d), real roots %s, >0 on grid (0,6): %s'%(m_plus2,N,set(rr2),pos2))
    print('       G(a,-2): mult(a-1)=%d (LN/2=%d), mult(a+1)=%d (N(L-2)/2=%d), real roots %s, >0 on (0,1)u(1,6) grid: %s, sign(a>1)=%s vs (-1)^n=%d, palindromic %s'%(m_min1,n,m_plus,N*(L-2)//2,set(rrm),posm,signm_big,(-1)**n,pal))
    print('       factor degrees/multiplicities of G(a,-2):', fac, 'content', sp.factor_list(Gm2)[0], ' time',round(time.time()-t0,1))
