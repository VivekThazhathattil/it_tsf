"""ML5: Bayesian optimisation in 1-D: GP posterior + EI after 6 evaluations, and regret of BO vs random search."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.stats import norm
k=lambda a,b,l=0.15:np.exp(-0.5*(a[:,None]-b[None,:])**2/l**2)
obj=lambda x:np.sin(12*x)*x+np.cos(5*x)*0.5+0.3*x**2
xg=np.linspace(0,1,1001);fg=obj(xg);fmin=fg.min()
def post(X,Y):
    Ki=np.linalg.inv(k(X,X)+1e-6*np.eye(len(X)));Ks=k(xg,X);m0=Y.mean();mu=m0+Ks@Ki@(Y-m0)
    s=np.sqrt(np.maximum(1-np.einsum('ij,jk,ik->i',Ks,Ki,Ks),1e-12)*Y.var()+1e-12);z=(Y.min()-mu)/s
    return mu,s,(Y.min()-mu)*norm.cdf(z)+s*norm.pdf(z)
def bo(seed,n0=3,T=12):
    r=np.random.default_rng(seed);X=r.random(n0);Y=obj(X);b=[Y.min()]
    for t in range(T):
        e=post(X,Y)[2];xn=xg[e.argmax()];X=np.r_[X,xn];Y=np.r_[Y,obj(xn)];b.append(Y.min())
    return np.array(b),X,Y
def rs(seed,n=3,T=12):
    r=np.random.default_rng(seed);return np.minimum.accumulate(obj(r.random(n+T)))[n-1:]
B=np.array([bo(s)[0] for s in range(100)]);R=np.array([rs(s) for s in range(100)])
_,X,Y=bo(3,T=3);mu,s,ei=post(X,Y);xn=xg[ei.argmax()]
fig,ax=plt.subplots(1,3,figsize=(13,3.4),gridspec_kw=dict(wspace=0.35))
ax[0].plot(xg,fg,'k-',label='objective');ax[0].plot(xg,mu,'r--',label='GP mean');ax[0].fill_between(xg,mu-2*s,mu+2*s,color='r',alpha=0.12,lw=0)
ax[0].plot(X,Y,'bo',ms=4,label='evaluations');ax[0].axvline(xn,c='g',ls=':');ax[0].set_xlabel('$x$');ax[0].set_ylabel('$f(x)$');ax[0].legend(loc='upper left',fontsize=8);ax[0].text(0.9,0.06,'(a)',transform=ax[0].transAxes)
ax[1].plot(xg,ei,'m-');ax[1].axvline(xn,c='g',ls=':');ax[1].set_xlabel('$x$');ax[1].set_ylabel('expected improvement');ax[1].text(0.9,0.9,'(b)',transform=ax[1].transAxes)
it=np.arange(3,16);ax[2].semilogy(it,(B-fmin).mean(0)+1e-12,'r--',label='Bayesian optimisation');ax[2].semilogy(it,(R-fmin).mean(0),'k-',label='random search')
ax[2].set_xlabel('number of evaluations');ax[2].set_ylabel('mean regret');ax[2].legend(loc='lower left');ax[2].text(0.9,0.9,'(c)',transform=ax[2].transAxes)
fs.save(fig,'ch33_ml_bo',source_data=['simulated'],params=dict(runs=100,lengthscale=0.15))
