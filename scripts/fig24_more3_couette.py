import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
mu,k,h,U=0.1,0.14,2e-3,3.0
y=np.linspace(0,h,401);s=y/h
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
for P,c,ls in [(0,'k','-'),(1,'r','--'),(-1,'b','-.')]:
    G=P*2*mu*U/h**2   # dp/dx=-G
    u=U*s+G/(2*mu)*y*(h-y); dudy=np.gradient(u,y); T=np.zeros_like(y)
    # k T''=-mu u'^2, T(0)=T(h)=0 : solve by cumulative integration
    f=-mu*dudy**2/k; I1=np.concatenate([[0],np.cumsum(0.5*(f[1:]+f[:-1])*np.diff(y))]); I2=np.concatenate([[0],np.cumsum(0.5*(I1[1:]+I1[:-1])*np.diff(y))])
    T=I2-I2[-1]*s
    q=np.trapz(u,y); diss=np.trapz(mu*dudy**2,y); tb=mu*dudy[0]; tt=mu*dudy[-1]
    print(P,'G',G,'q',q,'tau0',tb,'tauh',tt,'diss',diss,'Gq+tauU',G*q+ (tt*U),'Tmax',T.max())
    ax[0].plot(u,y*1e3,c=c,ls=ls,label=r'$P=%d$'%P); ax[1].plot(T,y*1e3,c=c,ls=ls,label=r'$P=%d$'%P)
ax[0].set_xlabel(r'$u$ (m/s)');ax[0].set_ylabel(r'$y$ (mm)');ax[1].set_xlabel(r'$T-T_w$ (K)');ax[1].set_ylabel(r'$y$ (mm)');ax[0].legend();ax[1].legend()
fig.tight_layout()
fs.save(fig,'ch24_more3_couette',params=dict(mu=mu,k=k,h=h,U=U))
