from figstyle import *
from scipy.stats import norm
mu=2.0
def Dq(w,L=12):
    e=np.concatenate([[-np.inf],np.arange(-L,L+w/2,w),[np.inf]]) if w<L else np.array([-np.inf,np.inf])
    P=np.diff(norm.cdf(e)); Q=np.diff(norm.cdf(e,mu)); m=(P>0)&(Q>0); return (P[m]*np.log(P[m]/Q[m])).sum()
ws=np.array([8,4,2,1,0.5,0.25,0.1]); print('mu^2/2',mu**2/2,[ (w,round(Dq(w),4)) for w in ws])
thr=lambda t:(norm.cdf(t)*np.log(norm.cdf(t)/norm.cdf(t,mu))+norm.sf(t)*np.log(norm.sf(t)/norm.sf(t,mu)))
ts=np.linspace(-1,3,201); print('1-bit best t',ts[np.argmax(thr(ts))],thr(ts).max(),'t=1',thr(1.0))
wp=2.0**np.arange(3,-5,-1); s2=np.linspace(0,4,200)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].semilogx(wp,[Dq(w) for w in wp],'ko-',ms=3,label='uniform bins of width $w$'); ax[0].axhline(mu**2/2,color='r',ls='--',label=r'$D(P\|Q)=\mu^2/2$')
ax[0].set_xlabel(r'bin width $w/\sigma$'); ax[0].set_ylabel('binned $D$ [nat]'); ax[0].legend(fontsize=7.5,loc='lower right')
ax[1].plot(s2,mu**2/(2*(1+s2)),'k',label=r'$Y=X+$noise, noise variance $s^2\sigma^2$'); ax[1].axhline(mu**2/2,color='r',ls='--',label='no noise')
ax[1].set_xlabel(r'noise-to-signal variance ratio $s^2$'); ax[1].set_ylabel(r'$D(P_Y\|Q_Y)$ [nat]'); ax[1].legend(fontsize=7.5,loc='upper right')
fig.tight_layout(); save(fig,'ch02_more2_dpi',params=dict(mu=mu))
