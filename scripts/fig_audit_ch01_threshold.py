import matplotlib; matplotlib.use('Agg')
import numpy as np, datetime
import matplotlib.pyplot as plt
from scipy.special import gammaln
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
p=0.1; H=-p*np.log2(p)-(1-p)*np.log2(1-p)
def succ(n,R):
    k=np.arange(n+1); lp=k*np.log(p)+(n-k)*np.log(1-p); lg=gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1); o=np.argsort(-lp)
    c=np.exp(lg[o]); pr=np.exp(lp[o]); cc=np.cumsum(c); M=2.0**(R*n)
    tot=0; cnt=0
    for ci,pi in zip(c,pr):
        if cnt+ci>=M: return tot+(M-cnt)*pi
        tot+=ci*pi; cnt+=ci
    return 1.0
Rs=np.linspace(0,1,201); cols=['k','r','b','c']; ls=['-','--','-.',':']
fig,ax=plt.subplots(figsize=(5.5,3.4))
for n,c,l in zip([50,200,1000],cols,ls): ax.plot(Rs,[succ(n,R) for R in Rs],color=c,ls=l,label=f'$n={n}$')
ax.axvline(H,color='g',lw=0.8); ax.text(H+0.01,0.05,'$H=0.469$',color='g',fontsize=9)
ax.set_xlabel('rate $R=r/n$ (bit per symbol)'); ax.set_ylabel('probability of correct decoding')
ax.set_xticks([0,0.2,H,0.6,0.8,1]); ax.set_xticklabels(['0','0.2','','0.6','0.8','1']); ax.set_yticks([0,0.5,1]); ax.legend(frameon=False,loc='center right'); ax.set_xlim(0,1); ax.set_ylim(0,1.02)
fig.tight_layout()
fig.savefig('figures/ch01_threshold_rate.pdf',metadata={'Title':'success probability of best block code vs rate','Subject':'script: scripts/fig_audit_ch01_threshold.py; created '+datetime.datetime.now().isoformat()+'; params: Bernoulli(0.1), n=50,200,1000, code lists 2^(nR) most probable blocks','Creator':'matplotlib'})
fig.savefig('C:/Users/tvivek/AppData/Local/Temp/claude/s/236100131297/scratchpad/th.png',dpi=90)
