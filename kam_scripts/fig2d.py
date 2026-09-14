import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
exec(open('scan2.py').read().split('print("=== T points')[0])

def field(L,a,lat,X,Y):
    G=np.zeros(X.shape)
    for i in range(X.shape[0]):
        for j in range(X.shape[1]):
            z=np.exp(X[i,j]+1j*Y[i,j])
            m=np.sort(np.abs(np.linalg.eigvals(T(L,a,z,lat))))[::-1]
            G[i,j]=np.log(m[0]/m[1])
    return G

L=4; N=260
panels=[('square',3.0,'FM  a=3   (square)',2.0),
        ('square',0.60,'AF  a=0.60  (square)',5.0),
        ('square',0.30,'AF  a=0.30  (square)',7.0),
        ('tri',   0.30,'AF  a=0.30  (triangular)',7.0)]
fig,ax=plt.subplots(1,4,figsize=(18,4.6))
for k,(lat,a,title,W) in enumerate(panels):
    x=np.linspace(-W,W,N); y=np.linspace(0,np.pi,N//2)
    X,Y=np.meshgrid(x,y); G=field(L,a,lat,X,Y)
    A=ax[k]
    A.contourf(X,Y/np.pi,np.log10(G+1e-12),levels=30,cmap='Blues_r')
    A.contour(X,Y/np.pi,G,levels=[1e-9],colors='crimson',linewidths=2.2)
    Ts=findT(L,a,lat,ng=6)
    for zT in Ts:
        if zT.imag>0: A.plot(np.log(abs(zT)),np.angle(zT)/np.pi,'o',ms=9,mfc='yellow',mec='k',zorder=5)
        A.plot(-np.log(abs(zT)),abs(np.angle(zT))/np.pi,'o',ms=9,mfc='yellow',mec='k',zorder=5)
    A.set_title(title+f"   [{len([t for t in Ts if t.imag>0])*2} T pts]",fontsize=11)
    A.set_xlabel(r'$\log|z|$'); A.axvline(0,color='0.6',lw=.7,ls='--')
    A.axhline(1,color='0.6',lw=.7,ls='--')
ax[0].set_ylabel(r'$\arg z\,/\,\pi$')
plt.tight_layout(); plt.savefig('/mnt/user-data/outputs/ising2d_equimodular_Tpoints.png',dpi=140)
print("saved")
