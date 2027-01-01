from figstyle import *
from scipy.stats import binom
p0,p1=0.3,0.6; D=p0*np.log2(p0/p1)+(1-p0)*np.log2((1-p0)/(1-p1))
fig,ax=plt.subplots(1,2,figsize=(6.6,3.0)); ns=np.unique(np.logspace(1,3.5,50).astype(int))
for eps,c,l in [(0.1,'k','-'),(0.001,'b','--')]:
    ex=[]
    for n in ns:
        t=binom.ppf(1-eps,n,p0); ex.append(-binom.logcdf(t,n,p1)/np.log(2)/n)
    ax[0].plot(ns,ex,color=c,ls=l,label=r'$\epsilon=%g$'%eps)
ax[0].axhline(D,color='r',lw=1.6); ax[0].text(12,D+0.01,r'$D(P_0\|P_1)=%.3f$'%D,color='r'); ax[0].set_xscale('log'); ax[0].set_ylim(0,0.5); ax[0].set_xlim(10,3200)
ax[0].set_xlabel('$n$'); ax[0].set_ylabel(r'$-\frac{1}{n}\log_2\beta_n$ [bit]'); ax[0].legend(loc='lower right')
q=0.5;a=0.7; Ds=a*np.log2(a/q)+(1-a)*np.log2((1-a)/(1-q)); ex=[];ub=[]
for n in ns: ex.append(-binom.logsf(np.ceil(a*n)-1,n,q)/np.log(2)/n)
ax[1].plot(ns,ex,'k-',label=r'exact tail $\Pr(\hat\tau(1)\geq 0.7)$'); ax[1].axhline(Ds,color='r',lw=1.6)
ax[1].plot(ns,Ds-np.log2(ns+1)/ns,'b--',label=r'$D^\ast-\frac{1}{n}\log_2(n+1)$'); ax[1].text(12,Ds+0.006,r'$D^\ast=D(0.7\|0.5)=%.3f$'%Ds,color='r')
ax[1].set_xscale('log'); ax[1].set_xlim(10,3200); ax[1].set_ylim(0,0.2); ax[1].set_xlabel('$n$'); ax[1].set_ylabel(r'$-\frac{1}{n}\log_2\Pr$ [bit]'); ax[1].legend(loc='upper right',fontsize=8)
fig.tight_layout(); save(fig,'ch02_stein',params=dict(p0=p0,p1=p1))
