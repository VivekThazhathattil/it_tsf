"""ch30 more2: extent of the logarithmic layer versus Re_tau for two lower-limit conventions."""
from figstyle import *
Ret=np.logspace(2,5,200); kap=0.39
up=0.15*Ret
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].loglog(Ret,up,'k-',label=r'upper limit $0.15\,Re_\tau$');ax[0].loglog(Ret,30+0*Ret,'r--',label=r'lower limit $30$');ax[0].loglog(Ret,3*np.sqrt(Ret),'b-.',label=r'lower limit $3\sqrt{Re_\tau}$')
ax[0].fill_between(Ret,np.maximum(30,0*Ret),np.maximum(up,30),where=up>30,color='0.9')
ax[0].set_xlabel(r'$Re_\tau$');ax[0].set_ylabel(r'$y^+$');ax[0].legend(fontsize=8);ax[0].set_ylim(5,2e4)
d1=np.log10(np.maximum(up/30,1));d2=np.log10(np.maximum(up/(3*np.sqrt(Ret)),1))
ax[1].semilogx(Ret,d1,'r--',label=r'lower limit $30$');ax[1].semilogx(Ret,d2,'b-.',label=r'lower limit $3\sqrt{Re_\tau}$');ax[1].axhline(1,color='gray',lw=0.6)
ax[1].set_xlabel(r'$Re_\tau$');ax[1].set_ylabel('decades of log layer');ax[1].legend(fontsize=8)
fig.tight_layout();save(fig,'ch30_more2_loglayer',params=dict(upper=0.15,lower=[30,'3sqrtRe']))
for R in (180,590,1000,2000,5200,1e4,4e4): print(R,round(0.15*R/30,2),round(np.log10(max(0.15*R/30,1)),2),round(0.15*R/(3*R**.5),2),round(np.log(max(0.15*R/30,1))/kap,2))
print(2000,40000)
