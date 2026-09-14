import sympy as sp, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from zvar import Zpoly
a,z=sp.symbols('a z')
L,N=2,4
P,_,_=Zpoly(L,N); F=sp.expand(P.as_expr())
co=[sp.lambdify(a,c,'numpy') for c in sp.Poly(F,z).all_coeffs()]
def zroots(av):
    c=np.array([complex(f(av)) for f in co]); return np.roots(np.trim_zeros(c,'f'))
# ---- amoeba: image of the complex curve under (log|a|, log|z|) ----
pts=[]
for lr in np.linspace(-3.5,3.5,260):
    for th in np.linspace(0,2*np.pi,260,endpoint=False):
        av=np.exp(lr)*np.exp(1j*th)
        for w in zroots(av):
            if abs(w)>0: pts.append((lr,np.log(abs(w))))
pts=np.array(pts)
# ---- real locus: a real -> which z are real ----
rl=[]
for av in np.concatenate([-np.geomspace(1e-3,1e3,900),np.geomspace(1e-3,1e3,900)]):
    for w in zroots(av):
        if abs(w.imag)<1e-8*max(abs(w),1) and abs(w)>0:
            rl.append((np.log(abs(av)),np.log(abs(w)),np.sign(av),np.sign(w.real)))
rl=np.array(rl)
fig,axs=plt.subplots(1,2,figsize=(13,5.6))
axs[0].hexbin(pts[:,0],pts[:,1],gridsize=200,cmap='Blues',bins='log',mincnt=1)
axs[0].set_title(f'AMOEBA of $\\tilde Z(a,z)=0$   (L={L}, N={N}, bidegree (12,8))')
axs[0].set_xlabel(r'$\log|a|$'); axs[0].set_ylabel(r'$\log|z|$')
axs[0].axvline(0,color='crimson',lw=1,ls='--'); axs[0].axhline(0,color='0.5',lw=1,ls=':')
axs[0].text(0.06,3.1,'$a=1$\n(infinite T)',color='crimson',fontsize=9)
m=(rl[:,2]<0)
axs[1].scatter(rl[m,0],rl[m,1],s=2,c=np.where(rl[m,3]<0,'crimson','navy'))
axs[1].axvline(0,color='crimson',lw=1,ls='--')
axs[1].axvline(np.log(0.4627552642),color='green',lw=1.4)
axs[1].text(np.log(0.4627552642)+0.05,-4,'fold\n$a$=0.46276',color='green',fontsize=9)
axs[1].set_title('real locus over $a<0$ ... and over $a>0$ (below)')
axs[1].set_xlabel(r'$\log|a|$'); axs[1].set_ylabel(r'$\log|z|$')
m2=(rl[:,2]>0)
axs[1].scatter(rl[m2,0],rl[m2,1],s=2,c=np.where(rl[m2,3]<0,'crimson','navy'),alpha=.6)
axs[1].grid(alpha=.2)
plt.tight_layout(); plt.savefig('/mnt/user-data/outputs/zero_curve_amoeba.png',dpi=150)
print("saved.  amoeba points:",len(pts),"  real-locus points:",len(rl))
print("\nreal locus over PHYSICAL a>0: how many real z, vs log|a|")
for av in [3.0,1.5,1.01,0.9,0.7,0.5,0.4627,0.4,0.2,0.05]:
    r=zroots(av); nr=int(np.sum(np.abs(r.imag)<1e-8*np.maximum(np.abs(r),1)))
    print(f"   a={av:7.4f}: {nr} of 8 roots real  ({'FM' if av>1 else 'AF'})")
