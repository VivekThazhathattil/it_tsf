import numpy as np
from scipy.stats import norm
rng=np.random.default_rng(0)
truth=lambda x:np.sin(2*np.pi*x); sg=lambda x:0.1+0.2*x
n=300; xtr=rng.uniform(0,0.7,n); ytr=truth(xtr)+sg(xtr)*rng.normal(size=n)
def feats(x,W,b): return np.tanh(np.outer(x,W)+b)
def fitone(seed,boot=True,nf=60,lam=1e-3):
    r=np.random.default_rng(seed); W=r.normal(size=nf)*4; b=r.uniform(-4,4,nf); idx=r.integers(0,n,n) if boot else np.arange(n)
    F=feats(xtr[idx],W,b); F=np.c_[F,np.ones(n)]; w=np.linalg.solve(F.T@F+lam*np.eye(nf+1),F.T@ytr[idx])
    res=ytr[idx]-F@w; g=np.linalg.solve(F.T@F+lam*np.eye(nf+1),F.T@np.log(res**2+1e-6)); return W,b,w,g   # second head: log variance regression
def pred(m,x): W,b,w,g=m; F=np.c_[feats(x,W,b),np.ones(len(x))]; return F@w,np.exp(F@g)*1.27   # 1.27: E[log chi2_1] correction ~ exp(1.27)
M=[fitone(s) for s in range(30)]
single=fitone(0,boot=False)
xe={'interpolation x in [0.1,0.7]':np.linspace(0.1,0.7,500),'near extrapolation (0.7,0.85]':np.linspace(0.71,0.85,300),'far extrapolation (0.85,1.2]':np.linspace(0.86,1.2,300)}
z=norm.ppf(0.95)
print('nominal 90% central intervals; coverage of NEW noisy observations y=truth+noise')
for name,xx in xe.items():
    yy=truth(xx)+sg(xx)*np.random.default_rng(1).normal(size=len(xx))
    P=np.array([pred(m,xx) for m in M]); mu=P[:,0].mean(0); epi=P[:,0].var(0); ale=np.full(len(xx),np.mean((ytr-np.mean([pred(m,xtr)[0] for m in M],0))**2))
    cov=lambda var:np.mean(np.abs(yy-mu)<=z*np.sqrt(var))
    m0,v0=pred(single,xx); homo=np.mean((ytr-pred(single,xtr)[0])**2)
    print(' %-32s rmse of mean %.3f | single homoscedastic: %.2f | ensemble epistemic only: %.2f | aleatoric only: %.2f | total: %.2f | mean epistemic sd %.3f aleatoric sd %.3f'%(name,np.sqrt(np.mean((mu-truth(xx))**2)),np.mean(np.abs(yy-m0)<=z*np.sqrt(homo)),cov(epi),cov(ale),cov(epi+ale),np.sqrt(epi.mean()),np.sqrt(ale.mean())))
