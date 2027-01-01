import numpy as np,matplotlib,datetime
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import binom
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
p=0.1;a=np.log2(1/p);b=np.log2(1/(1-p));H=p*a+(1-p)*b
f=np.linspace(0.5,1.5,401);fig,ax=plt.subplots(figsize=(6.2,3.4))
for n,c,ls in zip((100,1000,10000),('k','r','b'),('-','--',':')):
    kmax=np.floor(n*(f*H-b)/(a-b)+1e-12);pr=np.where(kmax>=0,binom.cdf(np.maximum(kmax,0),n,p),0)
    ax.plot(f,pr,color=c,ls=ls,label=r'$n=%d$'%n)
ax.axvline(1,color='g',ls='-.',lw=0.8);ax.axhline(0.5,color='gray',lw=0.5)
ax.set_xlabel(r'$t/H$');ax.set_ylabel(r'$\Pr\{X^n\in C_n(t)\}$');ax.set_xticks([0.5,0.75,1,1.25,1.5]);ax.set_yticks([0,0.5,1])
ax.legend(frameon=False,loc='upper left');fig.tight_layout()
fig.savefig('figures/ch01_p277thresh.pdf',metadata={'Title':'ch01 probability of the set of sequences with p>=2^{-nt}, Bernoulli(0.1)','Subject':'script: scripts/fig_audit_ch01_thresh.py; created '+datetime.datetime.now().isoformat()+'; params: p=0.1, n=100,1000,10000','Creator':'matplotlib'})
