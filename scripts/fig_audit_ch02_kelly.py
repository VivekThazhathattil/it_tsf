"""ch02 audit: long-run growth rate G(b) of a two-horse bet versus the staked fraction b."""
from figstyle import *
p=0.6; b=np.linspace(1e-3,1-1e-3,2000)
G=1+p*np.log2(b)+(1-p)*np.log2(1-b)
Gs=1+p*np.log2(p)+(1-p)*np.log2(1-p)
fig,ax=plt.subplots(figsize=(4.8,3.2))
ax.plot(b,G,'k-',label=r'$G(b)=1+p\log_2 b+(1-p)\log_2(1-b)$')
ax.axhline(0,color='r',ls='--',lw=1,label='break-even')
ax.plot([p],[Gs],'bo',label=r'Kelly $b^*=p=0.6$, $G^*=%.4f$'%Gs)
ax.set_xlim(0,1); ax.set_ylim(-1,0.1)
ax.set_xlabel(r'fraction $b$ of wealth staked on horse 1'); ax.set_ylabel(r'growth rate $G$ [bit per race]')
ax.set_xticks([0,0.2,0.4,0.6,0.8,1]); ax.set_yticks([-1,-0.8,-0.6,-0.4,-0.2,0])
ax.legend(loc='lower center',fontsize=8)
fig.tight_layout(); print(save(fig,'ch02_kelly_growth',params=dict(p=p)))
