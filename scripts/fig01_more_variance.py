from figstyle import *
from scipy.stats import norm
dx=0.25; x=np.arange(-8,8+dx,dx)
def ent(pdf):
    p=np.diff(pdf(np.r_[x-dx/2,x[-1]+dx/2])); p=p/p.sum(); p=p[p>0]; return -(p*np.log2(p)).sum()
cG=lambda t: norm.cdf(t,0,1); s=0.1
cB=lambda t: 0.5*norm.cdf(t,-1,s)+0.5*norm.cdf(t,1,s)
vG=1.0; vB=1+s**2; HG=ent(cG); HB=ent(cB)
print('H gauss',HG,'H bimodal',HB,'var',vG,vB)
xx=np.linspace(-4,4,2000)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(xx,norm.pdf(xx),'k',label=r'unimodal, $H_\Delta=%.2f$ bit'%HG)
ax[0].plot(xx,0.5*norm.pdf(xx,-1,s)+0.5*norm.pdf(xx,1,s),'r',ls=LS[1],label=r'bimodal, $H_\Delta=%.2f$ bit'%HB)
ax[0].set_xlim(-4,4); ax[0].set_ylim(0,4.6); ax[0].set_xlabel(r'$u/u_{\rm rms}$'); ax[0].set_ylabel('PDF'); ax[0].legend(loc='upper right',fontsize=8)
a=np.logspace(-1,2,50); P=np.array([.5,.25,.125,.125]); H=-(P*np.log2(P)).sum()
v=lambda a: a**2*(P*np.arange(4)**2).sum()-a**2*(P*np.arange(4)).sum()**2
ax[1].loglog(a,v(a),'b',label=r'$\mathrm{Var}(aX)=a^2\mathrm{Var}(X)$'); ax[1].loglog(a,np.full_like(a,H),'r',ls=LS[1],label=r'$H(aX)=H(X)$ [bits]')
ax[1].set_xlabel(r'scale factor $a$'); ax[1].set_ylabel('value'); ax[1].legend(loc='upper left',fontsize=8); ax[1].set_ylim(0.5,1e4)
fig.tight_layout(); save(fig,'ch01_more_variance',params=dict(dx=dx,s=s,HG=HG,HB=HB))
