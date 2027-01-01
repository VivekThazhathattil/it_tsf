from figstyle import *
from scipy.stats import norm
fa=np.logspace(-4,0,400)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
for d,c,ls in ((1,'k','-'),(2,'r','--'),(3,'b','-.')):
    ax[0].plot(fa,norm.sf(norm.isf(fa)-d),c,ls=ls,label=r"$d'=%d$ (AUC $=%.3f$)"%(d,norm.cdf(d/np.sqrt(2)))); print(d,'AUC',norm.cdf(d/np.sqrt(2)),'PD at PFA .05',norm.sf(norm.isf(.05)-d),'PD at 1e-3',norm.sf(norm.isf(1e-3)-d))
ax[0].plot(fa,fa,'0.5',ls=':',lw=1); ax[0].set_xscale('log'); ax[0].set_xlabel(r'false-alarm probability $P_{\rm FA}$'); ax[0].set_ylabel(r'detection probability $P_{\rm D}$'); ax[0].legend(fontsize=8,loc='lower right'); ax[0].set_ylim(0,1.02)
n=np.arange(1,401); a=0.3
for pf,c,ls in ((1e-1,'k','-'),(1e-3,'r','--'),(1e-6,'b','-.')):
    ax[1].plot(n,norm.sf(norm.isf(pf)-a*np.sqrt(n)),c,ls=ls,label=r'$P_{\rm FA}=10^{%d}$'%np.log10(pf))
print('n for PD=.9 at PFA 1e-3',((norm.isf(1e-3)+norm.isf(0.1))/a)**2)
ax[1].set_xlabel(r'number of independent samples $n$'); ax[1].set_ylabel(r'$P_{\rm D}$'); ax[1].legend(fontsize=8,loc='lower right'); ax[1].set_ylim(0,1.02)
fig.tight_layout(); save(fig,'ch03_more_roc',params=dict(a=a))
