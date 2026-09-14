import mpmath as mp
mp.mp.dps=60
def Tsym(a,z):
    r2=mp.sqrt(2)
    H=mp.matrix([[a**2, r2*a, 1],[r2*a, a**2+1, r2*a],[1, r2*a, a**2]])
    D=mp.matrix([[a,0,0],[0,z,0],[0,0,a*z**2]])
    return D*H
def rho_theta(a,z):
    ev=mp.eig(Tsym(a,z),left=False,right=False)
    lamR=z*(a**2-1)
    cx=[e for e in ev if abs(mp.im(e))>mp.mpf(10)**(-25)*max(abs(e),1)]
    if not cx: return None
    lc=cx[0]
    return mp.log(abs(lamR))-mp.log(abs(lc)), mp.arg(lc)
def J(a,z,h=mp.mpf(10)**-18):
    def R(p,q): return rho_theta(p,q)
    f=R(a,z)
    ra=(R(a+h,z)[0]-R(a-h,z)[0])/(2*h); rz=(R(a,z+h)[0]-R(a,z-h)[0])/(2*h)
    ta=(R(a+h,z)[1]-R(a-h,z)[1])/(2*h); tz=(R(a,z+h)[1]-R(a,z-h)[1])/(2*h)
    return ra*tz-rz*ta, f
print("=== high-precision recomputation of the reported anomaly ===")
print("   a = 0.0415, w ~ -1.4e4  ->  z = (w - sqrt(w^2-4))/2  (the |z|>1 branch)")
for wv in [mp.mpf('-1.0e4'),mp.mpf('-1.4e4'),mp.mpf('-2.0e4'),mp.mpf('-5.0e4')]:
    a=mp.mpf('0.0415')
    z=(wv-mp.sqrt(wv**2-4))/2
    out=J(a,z)
    if out is None: print(f"   w={mp.nstr(wv,4)}: no conjugate pair"); continue
    j,(rho,th)=out
    print(f"   w={mp.nstr(wv,5):>10}  z={mp.nstr(z,6):>12}  rho={mp.nstr(rho,6):>10}  theta/pi={mp.nstr(th/mp.pi,6)}  J={mp.nstr(j,6)}")
print("\n   for comparison, on the equimodular curve at the same a:")
a=mp.mpf('0.0415')
disc=(1-a**4)**2-4*a**6
zc=(-(1-a**4)-mp.sqrt(disc))/(2*a**3)
j,(rho,th)=J(a,zc)
print(f"   z_eq={mp.nstr(zc,8)}   rho={mp.nstr(rho,4)}   J={mp.nstr(j,6)}")
