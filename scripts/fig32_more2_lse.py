"""ch32 more2: linear stochastic estimation of a Gaussian random line field from p sensors."""
from figstyle import *
rng=np.random.default_rng(4); N=400; L=8.; x=np.linspace(0,L,N); ell=1.0
C=np.exp(-abs(x[:,None]-x[None,:])/ell)+1e-9*np.eye(N)   # exponential (OU) covariance, rho(r)=exp(-r/ell)
Lc=np.linalg.cholesky(C); u=Lc@rng.standard_normal(N)
def lse(idx):
    Caa=C[np.ix_(idx,idx)];Cua=C[:,idx]; Lm=Cua@np.linalg.inv(Caa); err=np.diag(C)-np.einsum('ij,ij->i',Lm,Cua); return Lm,err
sens={1:[100],2:[100,260],3:[60,200,330]}
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(x,u,'k-',label='true field')
for p,c,ls in [(1,'r','--'),(3,'b','-.')]:
    Lm,_=lse(sens[p]); ax[0].plot(x,Lm@u[sens[p]],c+ls,label='LSE, $p=%d$'%p)
ax[0].plot(x[sens[3]],u[sens[3]],'ko',ms=4);ax[0].set_xlabel(r'$x/\ell$');ax[0].set_ylabel('$u$ (unit variance)');ax[0].legend(fontsize=7)
for p,c,ls in [(1,'r','--'),(2,'g','-.'),(3,'b',':')]:
    _,err=lse(sens[p]); ax[1].plot(x,err,c+ls,label='$p=%d$ (theory)'%p)
    Z=Lc@rng.standard_normal((N,3000)); Lm,_=lse(sens[p]); sim=((Z-Lm@Z[sens[p]])**2).mean(1); ax[1].plot(x[::25],sim[::25],c+'o',ms=3)
ax[1].set_xlabel(r'$x/\ell$');ax[1].set_ylabel(r'error variance $\langle(u-\hat u)^2\rangle/\sigma_u^2$');ax[1].legend(fontsize=7)
fig.tight_layout();save(fig,'ch32_more2_lse',params=dict(ell=ell,L=L,sensors=sens))
for p in (1,2,3): print(p,'mean err var',lse(sens[p])[1].mean())
print('rho at 1 ell',np.exp(-1),'1-rho^2',1-np.exp(-2))
