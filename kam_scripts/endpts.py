import sympy as sp, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
ax,ay=sp.symbols('a_x a_y')
from foldcurve import C
print("=== exact endpoints of the fold arc ===")
for var,other,name in [(ay,ax,'a_y at a_x=0'),(ax,ay,'a_x at a_y=0')]:
    E=sp.factor(sp.expand(C.subs(other,0)))
    print(f"\n  {name}:  C|_{{{other}=0}} = {E}")
    for f,e in sp.factor_list(E)[1]:
        f=sp.expand(f)
        if not f.has(var): continue
        p=sp.Poly(f,var); rr=[r for r in p.real_roots()]
        good=[r for r in rr if 0<sp.N(r)<1]
        if good: print(f"     factor {sp.factor(f)}  -> roots in (0,1): {[str(sp.N(r,10)) for r in good]}")
# figure
P=sp.Poly(C,ay); co=[sp.lambdify(ax,c,'numpy') for c in P.all_coeffs()]
xs=np.linspace(1e-4,0.7557,400); ys=[]
for X in xs:
    c=np.array([float(f(X)) for f in co]); r=np.roots(np.trim_zeros(c,'f'))
    g=[x.real for x in r if abs(x.imag)<1e-7*max(abs(x),1) and 0<x.real<1]
    ys.append(g[0] if g else np.nan)
fig,a1=plt.subplots(figsize=(6.2,6))
a1.plot(xs,ys,'crimson',lw=2.5,label='fold locus  $\\Delta(a_x,a_y)=0$')
a1.plot([0.4627553],[0.4627553],'ko',ms=7); a1.annotate('isotropic fold\n0.4627553',(0.4627553,0.4627553),
    textcoords='offset points',xytext=(12,12),fontsize=9)
a1.plot([0,1],[0,1],'--',color='0.7',lw=1,label='isotropic line $a_x=a_y$')
a1.axhline(1,color='0.8',lw=1); a1.axvline(1,color='0.8',lw=1)
a1.set_xlim(0,1.25); a1.set_ylim(0,1.25)
a1.text(0.15,0.15,'zeros have\nLEFT the axis',fontsize=10,color='crimson')
a1.text(0.62,0.72,'all zeros on\nnegative real axis',fontsize=10)
a1.text(1.08,1.12,'FM\n(empty)',fontsize=10,color='0.4')
a1.set_xlabel('$a_x = e^{2K_x}$  (vertical bonds)'); a1.set_ylabel('$a_y = e^{2K_y}$  (horizontal bonds)')
a1.set_title('L=2, N=4 anisotropic Ising: fold locus of the zero variety')
a1.legend(loc='lower right',fontsize=9); a1.grid(alpha=.2)
plt.tight_layout(); plt.savefig('/mnt/user-data/outputs/fold_locus_aniso.png',dpi=150)
print("\nsaved figure")
