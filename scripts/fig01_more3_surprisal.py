import numpy as np
from scipy.stats import norm,t
import figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(5);N=4_000_000;D=1/16;nu=3;sc=np.sqrt((nu-2)/nu)  # t_nu scaled to unit variance
for k in (1,2,3,4,5,6):
    pg=2*norm.sf(k);pt=2*t.sf(k/sc,nu);print(k,'gauss p',pg,'bits',-np.log2(pg),'T 1kHz s',1/pg/1e3,'| t3 p',pt,'bits',-np.log2(pt),'T',1/pt/1e3)
res={}
for name,x,lp in (('g',rng.normal(size=N),lambda u:norm.logpdf(u)/np.log(2)),('t',sc*rng.standard_t(nu,N),lambda u:(t.logpdf(u/sc,nu)-np.log(sc))/np.log(2))):
    s=-(lp(x)+np.log2(D));res[name]=s;print(name,'H=E[s]',s.mean(),'std s (varentropy^.5)',s.std(),'frac of H from s>H+2std',((s*(s>s.mean()+2*s.std())).sum()/s.sum()))
bins=np.arange(0,22,1.0);fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
for (n,s),c,ls,l in zip(res.items(),'kr',['-','--'],['Gaussian','Student $t_3$']):
    h,_=np.histogram(s,bins=bins);w,_=np.histogram(s,bins=bins,weights=s)
    ax[0].plot(bins[:-1]+.5,h/len(s),color=c,ls=ls,label=l);ax[1].plot(bins[:-1]+.5,w/len(s),color=c,ls=ls,label=l+r', $H=%.2f$'%s.mean())
ax[0].set_xlabel('surprisal $s=-\\log_2 P(\\mathrm{bin})$ (bits)');ax[0].set_ylabel('fraction per 1-bit bin');ax[0].set_yscale('log');ax[0].set_ylim(1e-6,1);ax[0].legend()
ax[1].set_xlabel('surprisal $s$ (bits)');ax[1].set_ylabel('contribution to $H$ (bit per bin)');ax[1].legend()
fig.tight_layout();fs.save(fig,'ch01_more3_surprisal',params=dict(N=N,Delta='sigma/16'))
