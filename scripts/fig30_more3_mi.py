"""ch30 more3: mutual information between Gaussian variables and a modulation example with zero correlation."""
from figstyle import *
rng=np.random.default_rng(1)
def mi_hist(a,b,nb=20):
    H,_,_=np.histogram2d(a,b,bins=nb);p=H/H.sum();px=p.sum(1,keepdims=True);py=p.sum(0,keepdims=True);m=p>0
    return np.sum(p[m]*np.log2(p[m]/(px@py)[m]))
N=200000;rho=np.array([0.1,0.2,0.3,0.5,0.7,0.9]);est=[]
for r in rho:
    a=rng.standard_normal(N);b=r*a+np.sqrt(1-r**2)*rng.standard_normal(N);est.append(mi_hist(a,b))
est=np.array(est);th=-0.5*np.log2(1-rho**2);print(th,est)
L=rng.standard_normal(N);n=rng.standard_normal(N);s=(1+0.5*L)*n
print('corr(L,s)',np.corrcoef(L,s)[0,1],'corr(L,s^2)',np.corrcoef(L,s**2)[0,1],'MI(L;s)',mi_hist(L,s),'MI(L;s^2 clipped)',mi_hist(L,np.clip(s**2,0,20)),'MI(L,indep)',mi_hist(L,rng.standard_normal(N)))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1));rr=np.linspace(0,0.95,200)
ax[0].plot(rr,-0.5*np.log2(1-rr**2),'k-',label=r'$-\frac{1}{2}\log_2(1-\rho^2)$');ax[0].plot(rho,est,'ro',label='binned estimate, $N=2\\times10^5$')
ax[0].set_xlabel(r'correlation coefficient $\rho$');ax[0].set_ylabel('mutual information (bits)');ax[0].legend(fontsize=8)
idx=rng.choice(N,3000,replace=False);ax[1].plot(L[idx],s[idx],'k.',ms=2,alpha=0.5)
x=np.linspace(-3,3,50);ax[1].plot(x,2*np.abs(1+0.5*x),'r--',label=r'$\pm2\,|1+0.5L|$');ax[1].plot(x,-2*np.abs(1+0.5*x),'r--')
ax[1].set_ylim(-8,8);ax[1].set_xlabel(r'large-scale signal $L/\sigma_L$');ax[1].set_ylabel(r'small-scale signal $s/\sigma_n$');ax[1].legend(fontsize=8)
fig.tight_layout();save(fig,'ch30_more3_mi',params=dict(N=N,seed=1,a=0.5))
