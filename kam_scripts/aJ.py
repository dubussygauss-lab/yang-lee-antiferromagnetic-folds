import mpmath as mp, itertools
mp.mp.dps=30
def T(L,a,z):
    C=list(itertools.product([1,-1],repeat=L)); n=len(C)
    M=mp.zeros(n,n)
    for i,c in enumerate(C):
        for j,d in enumerate(C):
            intra=sum(1 for k in range(L-1) if d[k]==d[k+1])
            inter=sum(1 for k in range(L) if c[k]==d[k])
            up=sum(1 for x in d if x==1)
            M[i,j]=a**(intra+inter)*z**up
    return M
def lev(a,z):
    ev=mp.eig(T(4,a,z),left=False,right=False)
    re=[e for e in ev if abs(mp.im(e))<mp.mpf(10)**-18]
    cx=[e for e in ev if mp.im(e)>mp.mpf(10)**-18]
    lamR=max([e.real for e in re if e.real>0])
    mu=max(cx,key=lambda e:abs(e))
    return lamR, abs(mu), mp.arg(mu)
def rho_theta(a,u):
    z=-mp.e**u
    lamR,am,th=lev(a,z)
    return mp.log(lamR)-mp.log(am), th, z
def Jval(a,u,h=mp.mpf(10)**-10):
    # derivatives in (a,w); w = z+1/z, dz/dw = z^2/(z^2-1); common positive factor, sign unaffected
    r0,t0,z0=rho_theta(a,u)
    ra=(rho_theta(a+h,u)[0]-rho_theta(a-h,u)[0])/(2*h)
    ta=(rho_theta(a+h,u)[1]-rho_theta(a-h,u)[1])/(2*h)
    rz=(rho_theta(a,u+h)[0]-rho_theta(a,u+h*0-h)[0])/(2*h)
    tz=(rho_theta(a,u+h)[1]-rho_theta(a,u-h)[1])/(2*h)
    return ra*tz-rz*ta, r0
print("=== locate the equimodular arc (rho=0) and evaluate J there ===")
for av in ['0.19','0.20','0.1955','0.185','0.21']:
    a=mp.mpf(av)
    # bisect in u for rho = 0 near u ~ 5
    lo,hi=mp.mpf('4.5'),mp.mpf('5.8')
    flo=rho_theta(a,lo)[0]; fhi=rho_theta(a,hi)[0]
    if flo*fhi>0: print(f"  a={av}: no sign change of rho in u in [4.5,5.8]  ({mp.nstr(flo,4)},{mp.nstr(fhi,4)})"); continue
    for _ in range(60):
        m=(lo+hi)/2
        if rho_theta(a,m)[0]*flo>0: lo=m; flo=rho_theta(a,m)[0]
        else: hi=m
    u=(lo+hi)/2
    J,r=Jval(a,u)
    print(f"  a={av}: u={mp.nstr(u,10)}  w={mp.nstr(-mp.e**u-1/mp.e**u,8)}  rho={mp.nstr(r,3)}  J={mp.nstr(J,6)}")
