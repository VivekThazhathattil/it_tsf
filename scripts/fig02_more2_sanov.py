from figstyle import *
from scipy.optimize import brentq
f=np.arange(1,7); u=np.ones(6)/6
mean=lambda lam:(f*np.exp(lam*f)).sum()/np.exp(lam*f).sum()
lam=brentq(lambda l:mean(l)-4.5,0,3); q=np.exp(lam*f); q/=q.sum(); D=(q*np.log(q/u)).sum(); print('lam',lam,'q',q,'D nat',D,'bits',D/np.log(2))
ns=np.arange(5,301,5); lp=[]; 
pm=u.copy(); cur=np.array([1.0]); 
# distribution of sum via repeated convolution; sums offset by n
out={}
cur=np.array([1.0]) # sum=0
for n in range(1,301):
    cur=np.convolve(cur,u*1.0) ; 
    if n in ns:
        sums=np.arange(len(cur))+n   # sum values n..6n
        thr=int(np.ceil(4.5*n-1e-9)); P=cur[sums>=thr].sum(); out[n]=P
rate=np.array([-np.log(out[n])/n for n in ns]); print('rates',dict(zip(ns[[0,5,10,20,40,59]],rate[[0,5,10,20,40,59]])),'P(n=10)',out[10],'P(n=100)',out[100],'exp(-nD)n=100',np.exp(-100*D))
# prefactor fit: P ~ C/sqrt(n) exp(-nD)?  ratio
r=np.array([out[n]*np.exp(n*D)*np.sqrt(n) for n in ns]); print('P e^{nD} sqrt n',r[[5,20,40,59]])
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].bar(f-0.2,u,0.4,color='0.6',label='fair die'); ax[0].bar(f+0.2,q,0.4,color='r',label=rf'tilted, $\lambda={lam:.3f}$')
ax[0].set_xlabel('face value $a$'); ax[0].set_ylabel('probability'); ax[0].legend(fontsize=7.5,loc='upper left')
ax[1].plot(ns,rate,'k',label=r'exact $-\frac{1}{n}\ln\Pr$'); ax[1].axhline(D,color='r',ls='--',label=rf'$D(Q^*\|P)={D:.4f}$ nat')
ax[1].set_xlabel(r'number of throws $n$'); ax[1].set_ylabel('nat per throw'); ax[1].legend(fontsize=7.5)
fig.tight_layout(); save(fig,'ch02_more2_sanov',params=dict(thr=4.5))
