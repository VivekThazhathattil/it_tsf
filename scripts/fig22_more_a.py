import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy import stats
rng=np.random.default_rng(11)
# ---- 1 Jeffreys
p=np.linspace(0.001,0.999,999)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
ax[0].semilogy(p,1/(p*(1-p)),'k-',label='$J(p)$, parameter $p$');ax[0].semilogy(p,p*(1-p),'r--',label='$J(\\theta)$, parameter $\\theta=\\ln[p/(1-p)]$')
ax[0].set_xlabel('success probability $p$');ax[0].set_ylabel('Fisher information per trial');ax[0].set_ylim(1e-3,1e5);ax[0].legend(fontsize=8,loc='upper center')
ax[1].plot(p,stats.beta(0.5,0.5).pdf(p),'k-',label='Jeffreys prior $\\mathrm{Beta}(\\frac{1}{2},\\frac{1}{2})$')
n,k=10,0
ax[1].plot(p,stats.beta(0.5+k,0.5+n-k).pdf(p),'k-.',label='Jeffreys posterior ($0/10$)');ax[1].plot(p,stats.beta(1+k,1+n-k).pdf(p),'r--',label='uniform-prior posterior ($0/10$)')
ax[1].set_ylim(0,14);ax[1].set_xlim(0,0.6);ax[1].set_xlabel('success probability $p$');ax[1].set_ylabel('density');ax[1].legend(fontsize=8,loc='upper right')
fig.tight_layout()
fs.save(fig,'ch22_more_jeffreys')
print('posterior means',0.5/11,1/12,'medians',stats.beta(.5,10.5).median(),stats.beta(1,11).median(),'p95',stats.beta(.5,10.5).ppf(.95),stats.beta(1,11).ppf(.95))
# ---- 2 Cramer-Rao pitfalls
ns=np.arange(5,41);lam=2.0;R=200000
mc={'unb':[],'mle':[],'best':[]}
for n in ns:
    S=rng.gamma(n,1/lam,R)
    for key,est in [('unb',(n-1)/S),('mle',n/S),('best',(n-2)/S)]: mc[key].append(np.mean((est-lam)**2)*n/lam**2)
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.plot(ns,np.ones_like(ns),'k-',label='Cram\\\'er--Rao bound (unbiased)')
ax.plot(ns,ns/(ns-2.),'r--',label='unbiased $(n-1)/S$: $n/(n-2)$');ax.plot(ns,mc['unb'],'ro',ms=3)
ax.plot(ns,ns*(ns+2)/((ns-1)*(ns-2.)),'b-.',label='MLE $n/S$');ax.plot(ns,mc['mle'],'bs',ms=3)
ax.plot(ns,ns/(ns-1.),'g:',label='shrunk $(n-2)/S$');ax.plot(ns,mc['best'],'g^',ms=3)
ax.set_ylim(0.8,3.2);ax.set_xlabel('number of samples $n$');ax.set_ylabel('$n\\,\\mathrm{MSE}/\\lambda^2$');ax.legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch22_more_crb',params=dict(lam=lam,R=R))
print('n=5 MSE*n',ns[2],mc['unb'][2],5/3,mc['mle'][2],5*7/(4*3),mc['best'][2],5/4); i=ns.tolist().index(10);print('n=10',mc['unb'][i],10/8,mc['mle'][i],10*12/(9*8),mc['best'][i],10/9)
# ---- 3 Wilks
fig,ax=plt.subplots(figsize=(5.2,3.4));xs=np.linspace(0.01,12,400)
ax.semilogy(xs,stats.chi2(1).sf(xs),'k-',label='$\\chi^2_1$')
for n,c,l in [(5,'r','--'),(20,'b','-.'),(100,'g',':')]:
    S=rng.gamma(n,1.0,400000);T=2*(S-n-n*np.log(S/n))
    ax.semilogy(xs,[np.mean(T>x) for x in xs],c+l,label=f'simulated, $n={n}$')
    print('wilks n',n,'P(T>3.84)',np.mean(T>3.841),'P(T>6.63)',np.mean(T>6.635))
ax.set_ylim(1e-4,1.2);ax.set_xlabel('statistic $-2\\ln\\Lambda$');ax.set_ylabel('$\\Pr(-2\\ln\\Lambda>x)$');ax.legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch22_more_wilks')
# ---- 4 CV/AIC/BIC
n=40;sig=0.3;degs=np.arange(0,13);reps=400
def design(x,d): return np.vander(x,d+1,increasing=True)
f=lambda x:np.sin(2*np.pi*x)
xt=np.linspace(0,1,2000)
sel={'AIC':[],'BIC':[],'LOOCV':[],'test':[]};curve={'LOOCV':np.zeros(len(degs)),'test':np.zeros(len(degs))}
single=None
for r in range(reps):
    x=np.sort(rng.random(n));y=f(x)+sig*rng.standard_normal(n)
    aic=[];bic=[];cv=[];te=[]
    for d in degs:
        X=design(x*2-1,d) if False else np.polynomial.legendre.legvander(2*x-1,d)
        Hm=X@np.linalg.pinv(X);res=y-Hm@y;rss=np.sum(res**2)
        k=d+1;aic.append(n*np.log(rss/n)+2*k);bic.append(n*np.log(rss/n)+k*np.log(n))
        cv.append(np.mean((res/(1-np.diag(Hm)))**2))
        beta=np.linalg.lstsq(X,y,rcond=None)[0];te.append(np.mean((np.polynomial.legendre.legvander(2*xt-1,d)@beta-f(xt))**2)+sig**2)
    for kk,v in [('AIC',aic),('BIC',bic),('LOOCV',cv),('test',te)]: sel[kk].append(degs[int(np.argmin(v))])
    curve['LOOCV']+=np.array(cv)/reps;curve['test']+=np.array(te)/reps
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].semilogy(degs,curve['test'],'k-o',ms=3,label='true prediction error');ax[0].semilogy(degs,curve['LOOCV'],'r--s',ms=3,label='leave-one-out CV')
ax[0].axhline(sig**2,color='b',ls='-.',label='noise floor $\\sigma^2$');ax[0].set_xlabel('polynomial degree');ax[0].set_ylabel('mean squared error');ax[0].legend(fontsize=8);ax[0].set_ylim(0.05,5)
w=0.27
for j,(kk,c) in enumerate([('AIC','r'),('BIC','b'),('LOOCV','g')]):
    cnt=np.bincount(sel[kk],minlength=len(degs))/reps;ax[1].bar(degs+(j-1)*w,cnt,w,color=c,edgecolor='k',label=kk)
ax[1].set_xlabel('selected degree');ax[1].set_ylabel('fraction of datasets');ax[1].legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch22_more_cv',params=dict(n=n,sigma=sig,reps=reps))
for kk in ['AIC','BIC','LOOCV','test']: print(kk,'frac deg3',np.mean(np.array(sel[kk])==3),'frac>=6',np.mean(np.array(sel[kk])>=6));print(kk,'mean sel',np.mean(sel[kk]),'mode',np.bincount(sel[kk]).argmax(),'median',np.median(sel[kk]))
print('test err at argmin',degs[np.argmin(curve['test'])],curve['test'].min())
# ---- 5 ridge
rngr=np.random.default_rng(3);nn,pp=30,10;sg=1.0;tau=0.5
Z=rngr.standard_normal((nn,pp));C=0.8**np.abs(np.subtract.outer(range(pp),range(pp)));X=Z@np.linalg.cholesky(C).T
XtX=X.T@X;lams=np.logspace(-2,3,200);bv=[];vv=[]
for l in lams:
    B=np.linalg.inv(XtX+l*np.eye(pp));bv.append(tau**2*l*l*np.trace(B@B));vv.append(sg**2*np.trace(B@XtX@B))
bv=np.array(bv);vv=np.array(vv);tot=bv+vv
B0=np.linalg.inv(XtX);print('OLS var',sg**2*np.trace(B0),'ridge opt',lams[np.argmin(tot)],'sigma2/tau2',sg**2/tau**2,'min',tot.min())
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.loglog(lams,bv,'r--',label='bias$^2$');ax.loglog(lams,vv,'b-.',label='variance');ax.loglog(lams,tot,'k-',label='total mean-squared error')
ax.axvline(sg**2/tau**2,color='g',ls=':',label='$\\lambda=\\sigma^2/\\tau^2=4$')
ax.set_xlabel('ridge parameter $\\lambda$');ax.set_ylabel('mean squared error of $\\hat{\\beta}$');ax.legend(fontsize=8,loc='upper left');ax.set_ylim(0.1,30)
fig.tight_layout()
fs.save(fig,'ch22_more_ridge',params=dict(n=nn,p=pp,sigma=sg,tau=tau))
print('bias2/var at opt',bv[np.argmin(tot)],vv[np.argmin(tot)],'at 4:',np.interp(4,lams,tot))
# ---- 6 experimental design
th=np.linspace(-5,5,1501);dth=th[1]-th[0];prior=stats.norm.pdf(th,0,1)
ys=np.linspace(-3,3,801);dy=ys[1]-ys[0]
def eig(s,w,sg):
    m=np.tanh((s-th)/w);py=(stats.norm.pdf(ys[:,None],m[None,:],sg)*prior[None,:]).sum(1)*dth
    hy=-np.sum(py*np.log2(np.maximum(py,1e-300)))*dy;return hy-0.5*np.log2(2*np.pi*np.e*sg**2)
ss=np.linspace(-4,4,81);fig,ax=plt.subplots(figsize=(5.2,3.4))
out={}
for (w,sg,c,l) in [(0.2,0.1,'k','-'),(0.2,0.5,'r','--'),(1.5,0.1,'b','-.'),(1.5,0.5,'g',':')]:
    e=np.array([eig(s,w,sg) for s in ss]);out[(w,sg)]=e
    ax.plot(ss,e,c+l,label=f'$w={w}$, $\\sigma={sg}$');print('eig',w,sg,'max',e.max(),'at',ss[e.argmax()],'at s=2',np.interp(2,ss,e))
ax.set_xlabel('sensor position $s$ (prior: $\\theta\\sim N(0,1)$)');ax.set_ylabel('expected information gain (bit)');ax.legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch22_more_design')
