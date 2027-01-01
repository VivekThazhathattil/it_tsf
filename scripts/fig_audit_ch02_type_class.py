import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime
from scipy.special import gammaln
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
n,p=100,0.1
k=np.arange(1,41); q=k/n
lg=lambda x: np.log2(np.e)*x
logT=lg(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))
logP=logT+k*np.log2(p)+(n-k)*np.log2(1-p)
D=q*np.log2(q/p)+(1-q)*np.log2((1-q)/(1-p))
fig,ax=plt.subplots(figsize=(5.5,3.6))
ax.plot(k,logP,'k-o',ms=3,label=r'exact $\log_2 P(T)$')
ax.plot(k,-n*D,'r--',label=r'upper bound $-nD(q\|p)$')
ax.plot(k,-n*D-2*np.log2(n+1),'b:',label=r'lower bound $-nD-2\log_2(n+1)$')
ax.axvline(10,color='c',ls='-.',lw=.8)
ax.set_xlabel(r'number of ones $k=nq$ (type $q=k/n$)');ax.set_ylabel(r'$\log_2$ probability of the type class')
ax.set_xticks([1,10,20,30,40]);ax.set_ylim(-60,5);ax.set_yticks([-60,-40,-20,0])
ax.legend(fontsize=7.5,loc='lower center',frameon=False)
fig.tight_layout()
fig.savefig('figures/ch02_type_class.pdf',metadata={'Title':'Type class probability vs exponent','Subject':'script: scripts/fig_audit_ch02_type_class.py; created '+datetime.datetime.now().isoformat()+'; params: Bernoulli(0.1), n=100','Creator':'matplotlib'})
