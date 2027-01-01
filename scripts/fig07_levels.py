from figstyle import *
from scipy.stats import norm
fig,axs=plt.subplots(2,1,figsize=(5.2,3.6),sharex=True)
s=1.0;x=np.linspace(-4.6,4.6,800)
for ax,g,col in zip(axs,(3,15),('r','b')):
    a=np.sqrt(g+1)*s;M=int(round(np.sqrt(1+g)));cs=-a+s*(2*np.arange(M)+1)
    for c in cs: ax.plot(x,0.9*norm.pdf(x,c,s)/norm.pdf(0),color=col);ax.plot([c],[0],'o',color='k',ms=4)
    ax.axvline(-a,color='0.5',ls=':');ax.axvline(a,color='0.5',ls=':')
    ax.set_yticks([]);ax.set_ylim(0,1.3);ax.text(0,1.17,rf'SNR $\gamma={g}$: $M\approx\sqrt{{1+\gamma}}={M}$ levels, {np.log2(M):.0f} bit/sample',fontsize=8,ha='center')
axs[1].set_xlabel(r'received amplitude $y$ in units of noise rms $\sigma$');axs[1].set_xticks(range(-4,5));axs[0].set_ylabel('density');axs[1].set_ylabel('density')
fig.tight_layout();save(fig,'ch07_levels',params=dict(gammas=[3,15]))
