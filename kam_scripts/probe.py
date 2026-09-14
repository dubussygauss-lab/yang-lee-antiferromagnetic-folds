import sympy as sp, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from zvar import Zpoly
a,z=sp.symbols('a z')
L,N=2,4
P,_,_=Zpoly(L,N); F=sp.expand(P.as_expr())
co=[sp.lambdify(a,c,'numpy') for c in sp.Poly(F,z).all_coeffs()]
def Zt(av,zv):
    c=[complex(f(av)) for f in co]; return np.polyval(c,zv)
print("""=== PROBE PROTOCOL (Wei-Liu type) ===
 probe coherence  L(t) = Z(z)/Z(1)  with  z = exp[2*beta*(h_r + i*lambda*t)]
 => |z| = exp(2*beta*h_r)  set by the REAL field ;  arg z = 2*beta*lambda*t  set by TIME.

 KEY: fix the time so that arg z = pi, i.e.   t* = pi / (2*beta*lambda)   (ONE time, no scan)
 then  z = -exp(2*beta*h_r)  runs over the whole NEGATIVE REAL AXIS as h_r is swept.
 That is exactly where the antiferromagnetic Yang-Lee zeros live.
 => sweep the real field at fixed t*, and the coherence vanishes AT the zeros.\n""")
print("  a       #zeros of |L| on the negative real axis (i.e. in the h_r sweep)")
for av in [0.9,0.7,0.6,0.5,0.47,0.4627553,0.45,0.4,0.3,0.1]:
    r=np.roots(np.array([complex(f(av)) for f in co]))
    nz=int(np.sum((np.abs(r.imag)<1e-8*np.maximum(np.abs(r),1))&(r.real<0)))
    print(f"  {av:8.5f}   {nz}   {'  <-- FOLD' if abs(av-0.4627553)<1e-6 else ''}")
fig,axs=plt.subplots(1,2,figsize=(13,4.8))
hs=np.linspace(-4,4,4000)          # 2*beta*h_r
for avs,ttl,A in [([0.9,0.7,0.5],'above the fold  (8 zeros)',axs[0]),
                  ([0.45,0.35,0.2],'below the fold  (4 zeros + 2 dips)',axs[1])]:
    for av in avs:
        zv=-np.exp(hs)
        Lc=np.abs(Zt(av,zv))/abs(Zt(av,1.0))
        A.semilogy(hs/2,Lc/Lc.max(),lw=1.6,label=f'$a$={av}')
    A.set_xlabel(r'$\beta h_r$'); A.set_ylabel(r'$|\mathcal{L}|$ (normalised)')
    A.set_title(ttl); A.legend(fontsize=8); A.grid(alpha=.25); A.set_ylim(1e-8,2)
plt.tight_layout(); plt.savefig('/mnt/user-data/outputs/probe_signature.png',dpi=150)
print("\n  -> signature: the NUMBER of exact coherence zeros in the field sweep")
print("     drops 8 -> 4 as the temperature crosses the fold. The four that leave")
print("     the axis become finite-depth DIPS, not zeros.  That is directly measurable.")
