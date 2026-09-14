import sympy as sp, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from zvar import Zpoly
a,z=sp.symbols('a z')
L,N=2,4
P,_,_=Zpoly(L,N); F=sp.expand(P.as_expr())
co=[sp.lambdify(a,c,'numpy') for c in sp.Poly(F,z).all_coeffs()]
def zr(av):
    c=np.array([complex(f(av)) for f in co]); return np.roots(np.trim_zeros(c,'f'))
fig=plt.figure(figsize=(15,6.5))
# ---------- (1) the SURFACE: a complex, height = log|z| ----------
A=fig.add_subplot(121,projection='3d')
nx,ny=110,110
X=np.linspace(-1.6,1.6,nx); Y=np.linspace(-1.6,1.6,ny)
XX,YY=np.meshgrid(X,Y)
S=np.full((8,ny,nx),np.nan)
for i in range(ny):
    for j in range(nx):
        av=XX[i,j]+1j*YY[i,j]
        if abs(av)<1e-3: continue
        r=np.sort_complex(zr(av))
        w=np.sort(np.log(np.abs(r[np.abs(r)>0])))
        for k in range(min(8,len(w))): S[k,i,j]=w[k]
cm=plt.get_cmap('viridis')
for k in range(8):
    A.plot_surface(XX,YY,S[k],rstride=2,cstride=2,color=cm(k/7),alpha=.55,linewidth=0,antialiased=False)
A.set_xlabel('Re $a$'); A.set_ylabel('Im $a$'); A.set_zlabel(r'$\log|z|$')
A.set_title('the object: 8 sheets of $\\log|z|$ over the complex $a$-plane\n(real dim 2 surface in $\\mathbb{C}^2$; sheets merge at branch points)')
A.view_init(elev=22,azim=-58)
# ---------- (2) the physical slice: a real, zeros in the z-plane ----------
B=fig.add_subplot(122,projection='3d')
avs=np.concatenate([np.linspace(3.0,1.02,200),np.linspace(0.999,0.02,600)])
for av in avs:
    r=zr(av)
    col='navy' if av>1 else ('crimson' if av<0.4627552642 else 'seagreen')
    B.scatter(r.real,r.imag,np.full(len(r),av),s=1.2,c=col,alpha=.55)
th=np.linspace(0,2*np.pi,200)
B.plot(np.cos(th),np.sin(th),np.full(200,1.0),color='0.4',lw=1)
B.set_xlabel('Re $z$'); B.set_ylabel('Im $z$'); B.set_zlabel('$a$ (temperature)')
B.set_xlim(-3,3); B.set_ylim(-3,3); B.set_zlim(0,3)
B.set_title('physical slice: zeros in the $z$-plane as $a$ runs\nblue $a>1$ FM (on $|z|=1$), green AF above fold, red below fold')
B.view_init(elev=16,azim=-70)
plt.tight_layout(); plt.savefig('/mnt/user-data/outputs/zero_surface_3d.png',dpi=145)
print("saved")
