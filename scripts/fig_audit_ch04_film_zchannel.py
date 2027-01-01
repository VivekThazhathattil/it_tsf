# ch04 film-grain question (P421): I(alpha)/q for the Z-channel with p(1|1)=q, as q->0
import numpy as np, datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
H=lambda x:-x*np.log2(x)-(1-x)*np.log2(1-x)
a=np.linspace(1e-4,1-1e-4,2000)
fig,ax=plt.subplots(figsize=(5.2,3.4))
for q,c,l in zip([1e-1,1e-2,1e-4],['k','r','b'],['-','--','-.']):
    ax.plot(a,(H(a*q)-a*H(q))/q,c+l,lw=1.4,label=f'$q={q:g}$')
lim=-a*np.log2(a)
ax.plot(a,lim,'c:',lw=1.4,label=r'limit $q\to0$: $-\alpha\log_2\alpha$')
ax.plot([1/np.e],[np.log2(np.e)/np.e],'ko',ms=5)
ax.annotate(r'$\alpha=1/e$, $\log_2e/e=0.531$',(1/np.e,0.531),(0.5,0.62),arrowprops=dict(arrowstyle='->',lw=0.8),fontsize=9)
ax.set_xlim(0,1); ax.set_ylim(0,0.75)
ax.set_xticks([0,0.25,0.5,0.75,1]); ax.set_yticks([0,0.2,0.4,0.6])
ax.set_xlabel(r'probability of illuminating a cell, $\alpha$'); ax.set_ylabel(r'$I(X;Y)/q$ (bit per unit $q$)')
ax.legend(frameon=False,fontsize=8,loc='lower center'); fig.tight_layout()
fig.savefig('figures/ch04_film_zchannel.pdf',metadata={'Title':'Z-channel information per grain probability','Subject':'script scripts/fig_audit_ch04_film_zchannel.py; created '+datetime.datetime.now().isoformat(timespec='seconds')+'; params q=0.1,0.01,1e-4'})
