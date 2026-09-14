import sympy as sp, numpy as np, matplotlib, time
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
ax,ay=sp.symbols('a_x a_y')
from foldcurve import C
print("core discriminant degrees:",int(sp.degree(C,ax)),int(sp.degree(C,ay)))
P=sp.Poly(C,ax); co=[sp.lambdify(ay,c,'numpy') for c in P.all_coeffs()]
def bp(Y):
    c=np.array([complex(f(Y)) for f in co]); return np.roots(np.trim_zeros(c,'f'))
YS=np.linspace(0.02,1.15,340)
pts=[]
for Y in YS:
    for r in bp(Y): pts.append((r.real,r.imag,Y))
pts=np.array(pts)
real=np.abs(pts[:,1])<1e-7*np.maximum(np.abs(pts[:,0]),1)
fig=plt.figure(figsize=(14.5,6.4))
A=fig.add_subplot(121,projection='3d')
A.scatter(pts[~real,0],pts[~real,1],pts[~real,2],s=1.1,c='0.62',alpha=.5,label='complex branch points')
A.scatter(pts[real,0],pts[real,1],pts[real,2],s=7,c='crimson',label='REAL branch points = folds')
A.set_xlabel('Re $a_x$'); A.set_ylabel('Im $a_x$'); A.set_zlabel('$a_y$')
A.set_xlim(-2,2); A.set_ylim(-2,2); A.set_zlim(0,1.15)
A.set_title('branch points of the $a_x$-cover, moving with $a_y$\n(the fold happens where a conjugate pair lands on Im $a_x$=0)')
A.legend(fontsize=8,loc='upper left'); A.view_init(elev=18,azim=-62)
B=fig.add_subplot(122)
B.scatter(pts[~real,0],pts[~real,2],s=1.0,c='0.75')
B.scatter(pts[real,0],pts[real,2],s=9,c='crimson')
B.plot([0.4627553],[0.4627553],'k*',ms=13)
B.annotate('isotropic fold',(0.4627553,0.4627553),textcoords='offset points',xytext=(10,8),fontsize=9)
B.set_xlabel('Re $a_x$'); B.set_ylabel('$a_y$'); B.set_xlim(-0.2,1.3); B.set_ylim(0,1.15)
B.axvline(1,color='0.6',lw=1,ls='--'); B.axhline(1,color='0.6',lw=1,ls='--')
B.set_title('projection: real branch points trace the fold arc'); B.grid(alpha=.2)
plt.tight_layout(); plt.savefig('/mnt/user-data/outputs/branch_body_3d.png',dpi=150)
print("saved;  #real branch points found:",int(real.sum()),"of",len(pts))
