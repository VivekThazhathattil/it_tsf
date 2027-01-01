from figstyle import *
from scipy.special import gammaln
p=0.3; hb=-(p*np.log2(p)+(1-p)*np.log2(1-p)); n=np.arange(10,1001,10)
k=np.round(n*p); ph=k/n; h=-(ph*np.log2(ph)+(1-ph)*np.log2(1-ph))
lT=(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))/np.log(2); gap=n*h-lT; st=0.5*np.log2(2*np.pi*n*ph*(1-ph))
for nn in (10,100,1000):
    i=list(n).index(nn); print(nn,'log2|T|',lT[i],'nh',n[i]*h[i],'gap',gap[i],'stirling gap',st[i],'ratio 2^gap',2**gap[i])
fig,ax=plt.subplots(figsize=(4.6,3.1))
ax.semilogx(n,gap,'k',marker='o',ms=3,label=r'$nh(\tau)-\log_2|T_\tau|$ (exact)'); ax.semilogx(n,st,'r--',label=r'$0.5\log_2(2\pi n\tau_1\tau_0)$')
ax.semilogx(n,np.log2(n+1),'b-.',label=r'$\log_2(n+1)$ (crude bound)')
ax.set_xlabel(r'sequence length $n$'); ax.set_ylabel('bits'); ax.legend(fontsize=8,loc='upper left'); fig.tight_layout(); save(fig,'ch02_more_typeclass',params=dict(p=p))
