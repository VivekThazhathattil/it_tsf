import numpy as np
from scipy.stats import binom,multinomial
from scipy.special import gammaln
import figstyle as fs, matplotlib.pyplot as plt
Q=np.array([.5,.3,.2]);n=30;cnt=np.array([6,9,15]);t=cnt/n
D=lambda p,q:(p*np.log2(p/q)).sum()
d=D(t,Q);pe=multinomial.pmf(cnt,n,Q);print('D',d,'nD',n*d,'exact',pe,'upper',2**(-n*d),'lower',2**(-n*d)/(n+1)**3,'log2 exact',np.log2(pe))
print('multinomial count',np.exp(gammaln(n+1)-gammaln(cnt+1).sum()))
dd=D(np.array([.3125,.1875,.5]),Q);print('D event',dd,'binary',0.5*np.log2(.5/.2)+.5*np.log2(.5/.8))
print('exact tail n=30',binom.sf(14,30,.2),'2^-nD',2**(-30*dd),'(n+1)^-2 lower',2**(-30*dd)/31**2)
N=np.arange(10,401,10);ex=np.array([binom.sf(int(np.ceil(.5*m))-1,m,.2) for m in N])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].semilogy(N,ex,'ko-',ms=3,label='exact $\\Pr(N_3\\geq n/2)$');ax[0].semilogy(N,2.0**(-N*dd),'r--',label='$2^{-nD^*}$');ax[0].semilogy(N,2.0**(-N*dd)/(N+1)**2,'b-.',label='$2^{-nD^*}/(n+1)^2$')
ax[0].set_xlabel('number of samples $n$');ax[0].set_ylabel('probability');ax[0].legend(fontsize=8);ax[0].set_ylim(1e-40,1)
ax[1].plot(N,-np.log2(ex)/N,'ko-',ms=3,label=r'$-\frac{1}{n}\log_2$ exact');ax[1].axhline(dd,color='r',ls='--',label='$D^*=%.3f$ bit'%dd);ax[1].set_xlabel('number of samples $n$');ax[1].set_ylabel('exponent (bit/sample)');ax[1].legend();ax[1].set_ylim(0.2,0.5)
fig.tight_layout();fs.save(fig,'ch02_more3_sanov',params=dict(Q=list(Q)))
