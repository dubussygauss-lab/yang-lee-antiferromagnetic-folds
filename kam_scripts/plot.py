import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def loc(a, ns=6000):
    s=np.linspace(0,1,ns); R=4*s*(1-1/a**2)-2; d=np.sqrt(R.astype(complex)**2-4)
    return (R+d)/2,(R-d)/2

fig,ax=plt.subplots(1,4,figsize=(17,4.3))

# (1) FM
th=np.linspace(0,2*np.pi,400); ax[0].plot(np.cos(th),np.sin(th),lw=.6,color='0.8')
for a,cl in [(3.0,'C0'),(1.5,'C1'),(1.1,'C2')]:
    zp,zm=loc(a); ax[0].plot(zp.real,zp.imag,cl,lw=2.2); ax[0].plot(zm.real,zm.imag,cl,lw=2.2,label=f'a={a}')
ax[0].plot([-1],[0],'k.',ms=9); ax[0].set_title('FERRO  (a>1):  arc on |z|=1'); ax[0].legend(fontsize=8)
ax[0].set_aspect('equal'); ax[0].set_xlim(-1.4,1.4); ax[0].set_ylim(-1.4,1.4)

# (2) AF
for a,cl in [(0.5,'C0'),(0.2,'C1'),(0.05,'C2')]:
    zp,zm=loc(a)
    ax[1].plot(zp.real,zp.imag+0*zp.real,cl,lw=2.5); ax[1].plot(zm.real,zm.imag,cl,lw=2.5,label=f'a={a}')
ax[1].plot([-1],[0],'k.',ms=9); ax[1].axhline(0,color='0.85',lw=.6); ax[1].axvline(0,color='0.85',lw=.6)
ax[1].set_xscale('symlog',linthresh=1e-3); ax[1].set_ylim(-1,1)
ax[1].set_title('ANTIFERRO (a<1): segment on Re z<0'); ax[1].legend(fontsize=8)

# (3) blow-up at (a,z)=(1,-1): rotate eps around 0
ax[2].plot([-1],[0],'k.',ms=9)
for k,ph in enumerate(np.linspace(0,np.pi,7)):
    eps=2e-2*np.exp(1j*ph); a=np.sqrt(1+eps)
    zp,zm=loc(a)
    ax[2].plot(zp.real,zp.imag,color=plt.cm.viridis(k/6),lw=1.8)
    ax[2].plot(zm.real,zm.imag,color=plt.cm.viridis(k/6),lw=1.8)
ax[2].set_title(r'blow-up at $(a,z)=(1,-1)$:  $(z+1)^2=-4s\,\epsilon$'+'\n'+r'$\arg\epsilon:0\to\pi$  (FM$\to$AF)',fontsize=10)
ax[2].set_aspect('equal')

# (4) complex a: the loop closes at a purely imaginary
for a,cl,lab in [(0.35+0.9j,'C0','a=0.35+0.9i'),(0.12+0.98j,'C1','a=0.12+0.98i'),(1j,'C3','a=i  (LOOP)')]:
    zp,zm=loc(a); ax[3].plot(zp.real,zp.imag,cl,lw=2); ax[3].plot(zm.real,zm.imag,cl,lw=2,label=lab)
ax[3].plot([-1,1],[0,0],'k.',ms=9)
ax[3].set_title('complex temperature: locus self-intersects\nat z=+1 exactly when a is purely imaginary',fontsize=10)
ax[3].legend(fontsize=8); ax[3].set_aspect('equal')

for A in ax: A.set_xlabel('Re z'); A.grid(alpha=.15)
ax[0].set_ylabel('Im z')
plt.tight_layout(); plt.savefig('/mnt/user-data/outputs/ising1d_yanglee_surface.png',dpi=150)
print("saved")
