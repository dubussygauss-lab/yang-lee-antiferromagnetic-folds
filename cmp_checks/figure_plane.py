# Figure 2: the zeros of two chains (N=32) in the plane of the field, and the curve off the negative
# real axis of z on which the two largest eigenvalues of the transfer matrix have equal modulus.
# Zeros: exact integer polynomial for a=p/10^6 (a rounded to six digits), certified roots (python-flint).
# Curve: zero level of ln(|odd eigenvalue|/largest modulus of the even sector) on a grid, double precision.
import numpy as np, math, cmath, itertools, shutil, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from flint import fmpz_poly
S=list(itertools.product([0,1],repeat=2))
def zeros(T,N=32,q=10**6):
    p=round(math.exp(-2/T)*q)
    M=[[fmpz_poly([0]*sum(t)+[p**e*q**(3-e)]) for t in S for e in [(s[0]==t[0])+(s[1]==t[1])+(t[0]==t[1])]] for s in S]
    mul=lambda A,B:[[sum((A[i][k]*B[k][j] for k in range(4)),fmpz_poly([])) for j in range(4)] for i in range(4)]
    P=M
    for _ in range(N-1): P=mul(P,M)
    r=sum((P[i][i] for i in range(4)),fmpz_poly([])).complex_roots()
    return [complex(x) for x,m in r for _ in range(m)]
def ratios(a,x,y,T):
    z=-cmath.exp(2*(x+1j*y)/T); mu=(a*a-1)*z
    l=np.linalg.eigvals(np.array([[a**((s[0]==t[0])+(s[1]==t[1])+(t[0]==t[1]))*z**sum(t) for t in S] for s in S]))
    m=np.sort(abs(np.delete(l,np.argmin(abs(l-mu)))))[::-1]
    return math.log(abs(mu)/m[0]),math.log(m[0]/m[1])
U=bool(shutil.which('latex') and shutil.which('dvipng'))
plt.rcParams.update({'text.usetex':U,'font.family':'serif','font.serif':['Computer Modern Roman'] if U else ['cmr10'],'mathtext.fontset':'cm','axes.formatter.use_mathtext':True,'pdf.fonttype':42,'font.size':9,'axes.linewidth':.6,'xtick.direction':'in','ytick.direction':'in','xtick.major.width':.5,'ytick.major.width':.5})
fig,ax=plt.subplots(1,3,figsize=(5.6,2.0),sharey=True)
for A,T,s in zip(ax,(7,4,2),'abc'):
    a=math.exp(-2/T); h=np.array([(T/2*math.log(abs(z)),T/2*cmath.phase(-z)) for z in zeros(T)]); nr=abs(h[:,1])>1e-9
    if T<4/math.log(2):
        X=np.linspace(-9,9,721); Y=np.linspace(-.7,.7,141)
        A.contour(X,Y,[[ratios(a,x,y,T)[0] for x in X] for y in Y],levels=[0],colors='k',linewidths=.5)
    A.axhline(0,color='k',lw=.3,zorder=0); A.plot(h[:,0],h[:,1],'o',ms=2.2,mfc='k',mec='k',mew=0,zorder=3)
    d=max((abs(ratios(a,x,y,T)[0]) for x,y in h[nr]),default=0)
    print(f'k_BT={T}|J|: {len(h)} zeros, {nr.sum()} non-real; largest |ln(|odd eigenvalue|/largest even modulus)| at a non-real zero: {d:.1e}')
    A.set_xlim(-8.3,8.3); A.set_ylim(-.65,.65); A.set_xlabel(r'$\mathrm{Re}\,h/|J|$'); A.set_title(rf'({s}) $k_BT={T}\,|J|$',fontsize=9); A.set_xticks([-8,-4,0,4,8]); A.set_yticks([-.5,0,.5])
ax[0].set_ylabel(r'$(\mathrm{Im}\,h-\frac{\pi}{2}k_BT)/|J|$')
fig.tight_layout(pad=.4,w_pad=.8); fig.savefig('fig_plane.pdf')
