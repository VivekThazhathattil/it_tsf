import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime
from scipy import integrate
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
now=datetime.datetime.now().isoformat();n=1.2
s=np.logspace(0,1,300);k=s**-n
avg=integrate.quad(lambda t:t**-n,1,10)[0]/9
fig,ax=plt.subplots(figsize=(5.6,3.4))
ax.loglog(s,k,'k-',label=r'$k(t)/k_0=(t/t_0)^{-1.2}$')
ax.axhline(avg,color='r',ls='--',label=r'time average over $t_0\leq t\leq10t_0$: $0.205$')
ax.plot([1,10],[1,10**-n],'bo',ms=5);ax.plot(1,1,'bo');
ax.annotate(r'$k(t_0)=k_0$',(1,1),xytext=(1.25,1.0),color='b',fontsize=9,va='center')
ax.annotate(r'$k(10t_0)=0.063\,k_0$',(10,10**-n),xytext=(2.6,0.045),color='b',fontsize=9,arrowprops=dict(arrowstyle='->',color='b'))
ax.set_xlim(1,10);ax.set_ylim(0.04,1.3);ax.set_xticks([1,2,5,10]);ax.set_xticklabels(['1','2','5','10']);ax.set_yticks([0.05,0.1,0.2,0.5,1]);ax.set_yticklabels(['0.05','0.1','0.2','0.5','1'])
from matplotlib.ticker import NullFormatter;ax.xaxis.set_minor_formatter(NullFormatter());ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_xlabel(r'$t/t_0$');ax.set_ylabel(r'$k/k_0$');ax.legend(frameon=False,fontsize=8,loc='upper right')
fig.tight_layout()
fig.savefig('figures/ch10_decay_timeavg.pdf',metadata={'Title':'ch10 decaying turbulence: time average belongs to no instant','Subject':'script: scripts/fig_audit_ch10_decayavg.py; created '+now+'; params: n=1.2, window t0..10 t0','Creator':'matplotlib'})
fig.savefig('figures/_chk_ch10_decay.png',dpi=90)
print(avg)
