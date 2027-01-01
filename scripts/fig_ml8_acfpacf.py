import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy import signal
rng=np.random.default_rng(0); N=2000
def acf(x,K):
    x=x-x.mean(); n=len(x); c=np.array([x[:n-k]@x[k:]/n for k in range(K+1)]); return c/c[0]
def pacf(x,K):
    r=acf(x,K); phi=np.zeros((K+1,K+1)); phi[1,1]=r[1]; out=[1,r[1]]
    for k in range(2,K+1):
        phi[k,k]=(r[k]-phi[k-1,1:k]@r[1:k][::-1])/(1-phi[k-1,1:k]@r[1:k])
        for j in range(1,k): phi[k,j]=phi[k-1,j]-phi[k,k]*phi[k-1,k-j]
        out.append(phi[k,k])
    return np.array(out)
x=signal.lfilter([1],[1,-.6,.3],rng.normal(size=N+200))[200:]; y=signal.lfilter([1,.7,.4],[1],rng.normal(size=N+10))[10:]
K=12; lag=np.arange(1,K+1); b=1.96/np.sqrt(N)
fig,ax=plt.subplots(2,2,figsize=(6.6,4.4),sharex=True,sharey=True)
for j,(s,nm) in enumerate(((x,'AR(2)'),(y,'MA(2)'))):
    for i,(f,lab) in enumerate(((acf,'ACF'),(pacf,'PACF'))):
        v=f(s,K)[1:]; a=ax[i,j]; a.vlines(lag,0,v,color='k'); a.plot(lag,v,'ko',ms=3); a.axhline(0,color='k',lw=.6)
        a.axhline(b,color='r',ls='--',lw=.9); a.axhline(-b,color='r',ls='--',lw=.9); a.text(.97,.92,nm+' '+lab,transform=a.transAxes,ha='right',va='top')
        if j==0: a.set_ylabel('coefficient')
        if i==1: a.set_xlabel('lag $k$')
fig.tight_layout(); fs.save(fig,'ch33_ml_acfpacf',params=dict(N=N,ar2=[.6,-.3],ma2=[.7,.4],seed=0))
