import numpy as np
from scipy.special import gammaln
from scipy.stats import binom
import figstyle as fs, matplotlib.pyplot as plt
lc=lambda n,k:(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))/np.log(2)
h=lambda t:-(t*np.log2(t)+(1-t)*np.log2(1-t))
n,k=40,6; print('log2C',lc(n,k),'nh',n*h(k/n),'lower',n*h(k/n)-np.log2(n+1),'C',np.exp(lc(n,k)*np.log(2)))
print('two-part',np.ceil(lc(n,k))+np.ceil(np.log2(n+1)),'entropy p=0.1',n*h(0.1),'ptype',binom.pmf(k,n,0.1))
for q in (.9,.99,.999):
    km=int(binom.ppf(q,n,0.1));cnt=sum(np.exp(lc(n,j)*np.log(2)) for j in range(km+1));print(q,'kmax',km,'P',binom.cdf(km,n,.1),'count',cnt,'bits',np.log2(cnt),'ceil',np.ceil(np.log2(cnt)))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
kk=np.arange(1,40);ax[0].plot(kk,lc(40,kk),'ko',ms=3,label=r'$\log_2\binom{40}{k}$');t=np.linspace(.01,.99,200)
ax[0].plot(40*t,40*h(t),'r--',label=r'upper bound $nh_b(k/n)$');ax[0].plot(40*t,40*h(t)-np.log2(41),'b-.',label=r'lower bound $nh_b-\log_2(n+1)$')
ax[0].set_xlabel('number of ones $k$ in $n=40$ samples');ax[0].set_ylabel('bits');ax[0].legend(loc='lower center')
N=np.arange(10,401,10);kk=np.round(0.15*N)
ax[1].plot(N,N,'k-',label='raw: $n$ bits');ax[1].plot(N,lc(N,kk)+np.log2(N+1),'r--',label=r'index + type: $\log_2\binom{n}{k}+\log_2(n+1)$');ax[1].plot(N,N*h(kk/N),'b-.',label=r'$nh_b(k/n)$')
ax[1].set_xlabel('record length $n$ (samples)');ax[1].set_ylabel('code length (bits)');ax[1].legend()
fig.tight_layout();fs.save(fig,'ch01_more3_types',params=dict(n=40,k=6,frac=0.15))
