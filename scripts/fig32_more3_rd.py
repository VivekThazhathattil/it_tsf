"""ch32 more3: reverse water-filling versus hard POD truncation for lambda_i ~ i^-2."""
from figstyle import *
M=100;i=np.arange(1,M+1);lam=i**-2.0;lam/=lam.sum();tail=0.01
r=np.argmax(1-np.cumsum(lam)<=tail)+1
lo,hi=1e-12,1.
for _ in range(200):
    th=np.sqrt(lo*hi)
    if np.sum(np.minimum(lam,th))>tail: hi=th
    else: lo=th
th=lo;b=0.5*np.log2(np.maximum(lam/th,1));print(r,th,(lam>th).sum(),b.sum(),b[0],b[9],b[29])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].loglog(i,lam,'k-o',ms=2,label=r'$\lambda_i$');ax[0].axhline(th,color='r',ls='--',label=r'water level $\theta$');ax[0].axvline(r,color='b',ls='-.',label='hard truncation $r=%d$'%r)
ax[0].set_xlabel('mode index $i$');ax[0].set_ylabel('energy fraction $\\lambda_i$');ax[0].legend(fontsize=8,loc='lower left')
ax[1].plot(i,b,'k-');ax[1].axvline(r,color='b',ls='-.');ax[1].set_xlabel('mode index $i$');ax[1].set_ylabel(r'bits $\frac{1}{2}\log_2(\lambda_i/\theta)$ per snapshot')
fig.tight_layout();save(fig,'ch32_more3_rd',params=dict(M=M,tail=tail))
