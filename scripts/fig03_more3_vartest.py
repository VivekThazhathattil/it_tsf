import numpy as np
from scipy.stats import chi2
from scipy.optimize import minimize_scalar
import figstyle as fs, matplotlib.pyplot as plt
s0,s1=1.,2.;v0,v1=s0**2,s1**2
tau=np.log(v1/v0)/(1/v0-1/v1);print('tau',tau)
def err(n):
    a=chi2.sf(n*tau/v0,n);b=chi2.cdf(n*tau/v1,n);return a,b,(a+b)/2
D01=.5*(v0/v1-1+np.log(v1/v0))/np.log(2);D10=.5*(v1/v0-1+np.log(v0/v1))/np.log(2);print('D(P0||P1)',D01,'D(P1||P0)',D10)
lz=lambda l:-.5*np.log((1-l)/v0+l/v1)-((1-l)*.5*np.log(v0)+l*.5*np.log(v1))
r=minimize_scalar(lz,bounds=(0,1),method='bounded');lam=r.x;C=-r.fun/np.log(2);print('lambda*',lam,'C bits',C)
for n in (1,2,5,10,20):print(n,err(n))
n=np.arange(1,200);P=np.array([err(k)[2] for k in n]);nn=n[np.argmax(P<=1e-3)];print('n for Pe<=1e-3',nn,err(nn),'bits estimate log2(1e3)/C',np.log2(1e3)/C)
rng=np.random.default_rng(2);m=400000;x=rng.normal(0,s0,(m,10));print('MC alpha n=10',(np.mean(x**2,1)>tau).mean(),err(10)[0]);y=rng.normal(0,s1,(m,10));print('MC beta',(np.mean(y**2,1)<=tau).mean(),err(10)[1])
a=np.array([err(k)[0] for k in n]);b=np.array([err(k)[1] for k in n])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].semilogy(n,a,'k-',label=r'false alarm $\alpha_n$');ax[0].semilogy(n,b,'r--',label=r'miss $\beta_n$');ax[0].semilogy(n,P,'b-.',label=r'mean error $P_e$')
ax[0].axhline(1e-3,color='0.6',ls=':');ax[0].set_xlabel('samples per segment $n$');ax[0].set_ylabel('error probability');ax[0].legend(fontsize=8);ax[0].set_ylim(1e-8,1)
ax[1].plot(n,-np.log2(P)/n,'b-.',label=r'$-\frac{1}{n}\log_2P_e$');ax[1].axhline(C,color='b',ls='-',lw=.8,label='Chernoff $C=%.3f$'%C);ax[1].axhline(D01,color='k',ls='--',label='$D(P_0\\|P_1)=%.3f$'%D01);ax[1].axhline(D10,color='r',ls=':',label='$D(P_1\\|P_0)=%.3f$'%D10)
ax[1].set_xlabel('samples per segment $n$');ax[1].set_ylabel('exponent (bits per sample)');ax[1].legend(fontsize=8);ax[1].set_ylim(0,1.3)
fig.tight_layout();fs.save(fig,'ch03_more3_vartest',params=dict(sigma0=s0,sigma1=s1))
