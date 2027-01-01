"""ch22 round-5: James-Stein, Cauchy location Fisher/observed information, regression dilution, PRESS vs AIC."""
import numpy as np, figstyle as fs
from numpy.polynomial import legendre as L
from scipy import optimize
plt = fs.plt
rng = np.random.default_rng(5)
# (A) James-Stein
print('--- A'); d=10; R=200000; ths=np.r_[0,np.linspace(0.5,8,16)]
rm,rj,rp=[],[],[]
for t in ths:
    th=np.zeros(d); th[0]=t; X=th+rng.standard_normal((R,d)); s=(X**2).sum(1)
    js=(1-(d-2)/s)[:,None]*X; jp=np.maximum(1-(d-2)/s,0)[:,None]*X
    rm.append(((X-th)**2).sum(1).mean()); rj.append(((js-th)**2).sum(1).mean()); rp.append(((jp-th)**2).sum(1).mean())
print('theta',ths[:3],ths[-1]); print('MLE',rm[0],rm[-1],'JS',rj[0],rj[1],rj[4],rj[-1],'JS+',rp[0])
# theory at theta=0: risk = d-(d-2)^2 E[1/chi2_d] = d-(d-2)^2/(d-2)=2
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(ths,rm,'k-',label='MLE (the observation itself)'); ax.plot(ths,rj,'r--',label='James--Stein'); ax.plot(ths,rp,'b-.',label='positive-part James--Stein')
ax.set_xlabel(r'$\|\theta\|$, distance of true mean from target ($\sigma$)'); ax.set_ylabel('total squared error, $d=10$'); ax.set_ylim(0,11); ax.legend(fontsize=8,loc='center right')
fig.tight_layout(); fs.save(fig,'ch22_more5_js',params=dict(d=d,reps=R))
# also dependence on d at theta=0 and |theta|=3
for dd in [1,2,3,5,10,50]:
    th=np.zeros(dd); th[0]=3; X=th+rng.standard_normal((100000,dd)); s=(X**2).sum(1)
    c=np.maximum(1-(dd-2)/s,0) if dd>=3 else np.ones_like(s); print('d',dd,'theta=3 JS+ risk %.3f MLE %d'%((((c[:,None]*X-th)**2).sum(1)).mean(),dd))
# (B) Cauchy
print('--- B'); n=50; reps=6000; th0=0.0
x=rng.standard_cauchy((reps,n)); med=np.median(x,1); mean=x.mean(1)
def mle(row,m0):
    f=lambda t:-np.sum(np.log1p((row-t)**2))
    best=m0; 
    # robust: scan then refine
    g=np.linspace(m0-1.5,m0+1.5,61); v=[f(t) for t in g]; t0=g[int(np.argmax(v))]
    r=optimize.minimize_scalar(lambda t:-f(t),bounds=(t0-0.1,t0+0.1),method='bounded',options={'xatol':1e-8}); return r.x
ml=np.array([mle(x[i],med[i]) for i in range(reps)])
obs=np.array([np.sum(2*(1-(x[i]-ml[i])**2)/(1+(x[i]-ml[i])**2)**2) for i in range(reps)])
print('n var: MLE %.3f (theory 2) median %.3f (theory pi^2/4=%.3f) ; mean n*var is huge, IQR of mean %.3f vs IQR median %.3f'%(n*ml.var(),n*med.var(),np.pi**2/4,np.subtract(*np.percentile(mean,[75,25])),np.subtract(*np.percentile(med,[75,25]))))
print('observed info/n: mean %.3f sd %.3f (Fisher 0.5)'%((obs/n).mean(),(obs/n).std()))
ns=[5,10,20,50,100,200,400]; vm=[];vmed=[];vmean=[]
for nn in ns:
    xx=rng.standard_cauchy((3000,nn)); vmed.append(nn*np.median(xx,1).var()); mm=np.array([mle(r,np.median(r)) for r in xx[:1500]]); vm.append(nn*mm.var()); vmean.append(np.subtract(*np.percentile(xx.mean(1),[75,25])))
print(ns,'\nMLE n*var',np.round(vm,3),'\nmedian n*var',np.round(vmed,3),'\nmean IQR',np.round(vmean,3))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].semilogx(ns,vm,'ko-',label='MLE'); ax[0].semilogx(ns,vmed,'rs--',label='sample median'); ax[0].axhline(2,color='b',ls='-.',label='$1/I_1=2$'); ax[0].axhline(np.pi**2/4,color='c',ls=':',label='$\\pi^2/4$')
ax[0].set_xlabel('sample size $n$'); ax[0].set_ylabel('$n\\times$ variance of the estimate'); ax[0].legend(fontsize=8)
ax[1].loglog(ns,np.array(vmean),'ko-',label='IQR of sample mean'); ax[1].loglog(ns,2*0.6745*np.sqrt(2/np.array(ns))*1.0,'r--',label=r'MLE, theory $\propto n^{-1/2}$')
ax[1].set_xlabel('sample size $n$'); ax[1].set_ylabel('interquartile range'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch22_more5_cauchy',params=dict(ns=ns))
# (C) regression dilution
print('--- C'); N=5000; sx=1.0; beta=2.0; ratios=np.linspace(0,2,9); sl=[]
for r in ratios:
    xt=rng.normal(0,sx,N); y=beta*xt+0.5*rng.standard_normal(N); xo=xt+np.sqrt(r)*sx*rng.standard_normal(N)
    sl.append(np.cov(xo,y)[0,1]/xo.var())
lam=1/(1+ratios); print(np.round(sl,3),np.round(beta*lam,3))
r=0.25; xt=rng.normal(0,1,200000); y=2*xt+0.5*rng.standard_normal(200000); xo=xt+0.5*rng.standard_normal(200000)
rho_t=np.corrcoef(xt,y)[0,1]; rho_o=np.corrcoef(xo,y)[0,1]; print('rho true %.4f obs %.4f  MI true %.4f obs %.4f bits'%(rho_t,rho_o,-0.5*np.log2(1-rho_t**2),-0.5*np.log2(1-rho_o**2)),'slope',np.cov(xo,y)[0,1]/xo.var(),'corrected',np.cov(xo,y)[0,1]/xo.var()/ (1/(1+r)), 'reverse regression slope y on x? x on y inverse', y.var()/np.cov(xo,y)[0,1])
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(ratios,sl,'ko',label='simulated OLS slope'); rr=np.linspace(0,2,100); ax.plot(rr,beta/(1+rr),'r--',label=r'$\beta/(1+\sigma_\eta^2/\sigma_x^2)$')
ax.set_xlabel(r'noise-to-signal variance ratio $\sigma_\eta^2/\sigma_x^2$'); ax.set_ylabel('fitted slope (true $\\beta=2$)'); ax.legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch22_more5_dilution',params=dict(N=N))
# (D) PRESS vs AIC
print('--- D'); 
def design(x,d): return L.legvander(2*x-1,d)
def fitstats(x,y,d):
    X=design(x,d); Hh=X@np.linalg.pinv(X); r=y-Hh@y; n=len(y); loo=np.mean((r/(1-np.diag(Hh)))**2); return np.sum(r**2),loo,np.diag(Hh)
n=30; x=np.sort(rng.uniform(0,1,n)); y=np.sin(2*np.pi*x)+0.3*rng.standard_normal(n); degs=np.arange(0,13)
rss=[];loo=[];
for d in degs:
    a,b,hh=fitstats(x,y,d); rss.append(a); loo.append(b)
    # brute-force check
    if d in (3,7):
        e=[]
        for i in range(n):
            m=np.ones(n,bool); m[i]=False; c=np.linalg.lstsq(design(x[m],d),y[m],rcond=None)[0]; e.append((y[i]-design(x[i:i+1],d)@c)[0])
        print('d',d,'LOO brute %.6f hat-trick %.6f'%(np.mean(np.array(e)**2),b))
rss=np.array(rss); loo=np.array(loo); aic=n*np.log(rss/n)+2*(degs+2); bic=n*np.log(rss/n)+(degs+2)*np.log(n)
print('selected: LOO',degs[np.argmin(loo)],'AIC',degs[np.argmin(aic)],'BIC',degs[np.argmin(bic)],'train rss/n',np.round(rss/n,4)[:8],'loo',np.round(loo,4)[:8])
sel={'loo':[],'aic':[],'bic':[]}
for rep in range(400):
    x=rng.uniform(0,1,n); y=np.sin(2*np.pi*x)+0.3*rng.standard_normal(n); R=[];Lo=[]
    for d in degs[:11]: a,b,_=fitstats(x,y,d); R.append(a); Lo.append(b)
    R=np.array(R); dd=degs[:11]; sel['loo'].append(dd[np.argmin(Lo)]); sel['aic'].append(dd[np.argmin(n*np.log(R/n)+2*(dd+2))]); sel['bic'].append(dd[np.argmin(n*np.log(R/n)+(dd+2)*np.log(n))])
for k,v in sel.items(): v=np.array(v); print(k,'median',np.median(v),'mean %.2f'%v.mean(),'frac deg 3..5: %.2f'%np.mean((v>=3)&(v<=5)),'frac>=8: %.2f'%np.mean(v>=8))
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.semilogy(degs,rss/n,'ko-',label='training error $\\mathrm{RSS}/n$'); ax.semilogy(degs,loo,'rs--',label='leave-one-out error (hat-matrix formula)')
ax2=ax; ax.axhline(0.09,color='b',ls='-.',label='noise variance $0.09$')
ax.set_xlabel('polynomial degree $d$'); ax.set_ylabel('mean squared error'); ax.legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch22_more5_press',params=dict(n=n))
