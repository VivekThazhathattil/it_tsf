from figstyle import *
from scipy.stats import skewnorm,norm
e=np.arange(-4.5,5,1.0); c=0.5*(e[1:]+e[:-1]); kk=4.0
a_=8.0; dl=a_/np.sqrt(1+a_**2); m_=dl*np.sqrt(2/np.pi); s_=np.sqrt(1-m_**2); Pc=skewnorm.cdf(m_+s_*e,a_); P=np.diff(Pc); Pt=P.sum(); P=P/Pt
Q=np.diff(norm.cdf(e)); Q=Q/Q.sum()
t1=P*np.log2(P/Q); t2=Q*np.log2(Q/P)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.3))
w=0.38; ax[0].bar(c-w/2,P,w,color='r',edgecolor='k',label='$P$ (skewed)'); ax[0].bar(c+w/2,Q,w,color='b',edgecolor='k',label='$Q$ (Gaussian)')
ax[0].set_xlabel("$u'/u_{rms}$ (bin centre)"); ax[0].set_ylabel('probability'); ax[0].legend(loc='upper center',bbox_to_anchor=(0.5,-0.22),ncol=2)
ax[1].plot(c,t1,'r-o',ms=4,label='$P\\log(P/Q)$: sums to $D(P\\|Q)=%.3f$'%t1.sum()); ax[1].plot(c,t2,'b--s',ms=4,label='$Q\\log(Q/P)$: sums to $D(Q\\|P)=%.3f$'%t2.sum()); ax[1].axhline(0,color='k',lw=0.6)
ax[1].set_xlabel("$u'/u_{rms}$ (bin centre)"); ax[1].set_ylabel('contribution [bit]'); ax[1].legend(fontsize=7.5,loc='upper center',bbox_to_anchor=(0.5,-0.22))
fig.tight_layout(); save(fig,'ch02_kl_pointwise',params=dict(a=a_)); print(t1.sum(),t2.sum(),P.round(3),Q.round(3),Pt)
