import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, shutil
USETEX=bool(shutil.which('latex') and shutil.which('dvipng'))
plt.rcParams.update({'text.usetex':USETEX,'font.family':'serif','font.serif':['Computer Modern Roman'] if USETEX else ['cmr10'],'mathtext.fontset':'cm','axes.formatter.use_mathtext':True,'pdf.fonttype':42,'font.size':9,'axes.linewidth':.6,'xtick.direction':'in','ytick.direction':'in','xtick.major.width':.5,'ytick.major.width':.5})
# ---------- Fig 1: real zeros against temperature
def G(a): return [a**12,8*a**9,4*a**6*(4+3*a**2-a**6),8*a**3*(1+3*a**2+3*a**4-3*a**6),2*(1+15*a**4-9*a**8+a**12)]
Tc=-2/np.log(0.4627552565)
fig,ax=plt.subplots(1,2,figsize=(5.4,2.5),sharey=True)
T=np.linspace(.25,7,1500); K=1/T; a=np.exp(-2*K)
for k in range(1,5):
    c=np.cos((2*k-1)*np.pi/16)**2; x=np.arcsinh(np.sqrt(c*(np.exp(4*K)-1)))
    for s in (1,-1): ax[0].plot(T,s*x/K,'k',lw=.8)
T2=np.concatenate([np.linspace(.25,Tc-1e-6,900),Tc+np.geomspace(1e-7,7-Tc,900)]); br=[[] for _ in range(4)]
for t in T2:
    av=np.exp(-2/t); r=np.roots(G(av)); r=np.sort_complex(r)
    re=sorted([x.real for x in r if abs(x.imag)<1e-7*abs(x)])
    hs=[np.arccosh(-w/2)*t/2 for w in re]          # w=-2cosh(2x), h/|J| = x/K
    for j in range(4): br[j].append(hs[j] if j<len(hs) else np.nan)
br=np.array(br)
# order consistently: sorted h descending; below Tc only 2 real -> they are the two smallest |w|? place them by continuity
for j in range(4):
    for s in (1,-1): ax[1].plot(T2,s*br[j],'k',lw=.8)
hc=np.interp(Tc+1e-7,T2[900:],br[0][900:])
for s in (1,-1): ax[1].plot([Tc],[s*br[2,900]],'ko',ms=2.5)
for A,ttl in zip(ax,('(a) one chain, $N=8$','(b) two chains, $N=4$')):
    A.set_xlim(0,7); A.set_ylim(-6,6); A.set_xlabel(r'$k_BT/|J|$'); A.set_title(ttl,fontsize=9); A.axhline(0,color='k',lw=.3)
ax[0].set_ylabel(r'$\mathrm{Re}\,h/|J|$')
ax[1].annotate('collision',xy=(Tc,br[2,900]),xytext=(.45,.75),fontsize=8,arrowprops=dict(arrowstyle='-',lw=.4))
fig.tight_layout(); fig.savefig('fig_zeros.pdf')
print('Tc',Tc,'branches at 2.0:',br[:,np.argmin(abs(T2-2))],'at 3:',br[:,np.argmin(abs(T2-3))],'h at collision',np.nanmax(br[:,900]),br[:,900])
# ---------- Fig 3: lattice
fig,ax=plt.subplots(figsize=(3.0,1.5)); L,N=3,8
for r in range(L):
    ax.plot([-.6,N-.4],[r,r],'k',lw=.7); ax.plot([-.6,-.95],[r,r],'k',lw=.7,ls=(0,(1,1.5))); ax.plot([N-.4,N-.05],[r,r],'k',lw=.7,ls=(0,(1,1.5)))
for j in range(N): ax.plot([j,j],[0,L-1],'k',lw=.7)
for r in range(L):
    for j in range(N): ax.plot(j,r,'o',ms=4.2,mfc='k' if (r+j)%2 else 'w',mec='k',mew=.7)
ax.text(N/2-.5,-.75,r'$N$ sites, closed',ha='center',fontsize=8); ax.text(-1.5,1,r'$L$ chains',rotation=90,va='center',fontsize=8)
ax.set_xlim(-1.9,N+.3); ax.set_ylim(-1.1,L-.5); ax.axis('off'); fig.tight_layout(pad=.2); fig.savefig('fig_lattice.pdf')
# ---------- Fig 4: interior row with gaps 2 and 3, free sites of an outer row
fig,ax=plt.subplots(figsize=(4.4,1.35)); N=12; X=[0,2,4,7,10]   # gaps 2,2,3,3,2
for r in (0,1):
    ax.plot([-.6,N-.4],[r,r],'k',lw=.6); ax.plot([-.6,-.95],[r,r],'k',lw=.6,ls=(0,(1,1.5))); ax.plot([N-.4,N-.05],[r,r],'k',lw=.6,ls=(0,(1,1.5)))
for j in range(N):
    ax.plot([j,j],[0,1],'k',lw=.6)
    ax.plot(j,0,'o',ms=5,mfc='k' if j in X else 'w',mec='k',mew=.7)
    if j in X: ax.plot(j,1,'x',ms=4.5,mec='k',mew=.8,zorder=3); ax.plot(j,1,'o',ms=5,mfc='w',mec='w',zorder=2)
    else: ax.plot(j,1,'o',ms=5,mfc='0.75',mec='k',mew=.7)
gaps=[(0,2),(2,4),(4,7),(7,10),(10,12)]
for a0,b0 in gaps:
    g=b0-a0; ax.annotate('',xy=(a0+.08,-.55),xytext=(b0-.08,-.55),arrowprops=dict(arrowstyle='<->',lw=.5,shrinkA=0,shrinkB=0)); ax.text((a0+b0)/2,-1.05,str(g),ha='center',fontsize=8)
    ax.text((a0+b0)/2,1.42,r'$1+u$' if g==2 else r'$1+2u$',ha='center',fontsize=8)
ax.text(-1.3,0,'interior',ha='right',va='center',fontsize=8); ax.text(-1.3,1,'outer',ha='right',va='center',fontsize=8)
ax.set_xlim(-3.4,N+.3); ax.set_ylim(-1.4,1.9); ax.axis('off'); fig.tight_layout(pad=.2); fig.savefig('fig_rows.pdf')
# ---------- Fig 5: phase of the complex pair and its modulus for two chains
def arc(a,n=4000):
    out=[]
    for t in np.exp(np.linspace(0,np.log(1/a)*10,n)):
        z=-t; c=[1,-(a**3*(1+z*z)+(1+a*a)*z),-a*a*(1-a*a)*z*((1+a*a)*z+a*(1+z*z)),a*a*(1-a*a)**3*z**3]
        r=np.roots(c); cx=[x for x in r if x.imag>1e-9*abs(x)]
        if cx: out.append((np.log(t)/np.log(1/a),np.angle(cx[0])/np.pi,(1-a*a)*t/abs(cx[0])))
    return np.array(out)
fig,ax=plt.subplots(1,2,figsize=(5.4,2.3))
for a,ls in ((0.8,'-'),(0.6,'--')):
    A=arc(a); lab=r'$k_BT=%.2f\,|J|$'%(-2/np.log(a))
    ax[0].plot(A[:,0],A[:,1],'k',ls=ls,lw=.9,label=lab); ax[1].plot(A[:,0],A[:,2],'k',ls=ls,lw=.9)
    print('a',a,'arc h/|J| from %.3f to %.3f; max p/r %.4f at %.3f'%(A[0,0],A[-1,0],A[:,2].max(),A[A[:,2].argmax(),0]))
ax[0].set_ylabel(r'$\phi/\pi$'); ax[1].set_ylabel(r'$p/r$'); ax[1].axhline(1,color='k',lw=.4,ls=':')
ax[0].set_ylim(0,1.02); ax[1].set_ylim(0,1.2); ax[0].legend(frameon=False,fontsize=7.5,loc='upper right',handlelength=1.8)
for A_,ttl in zip(ax,('(a)','(b)')): A_.set_xlabel(r'$\mathrm{Re}\,h/|J|$'); A_.set_xlim(0.9,8.8); A_.set_title(ttl,fontsize=9,loc='left')
fig.tight_layout(); fig.savefig('fig_phase.pdf')
