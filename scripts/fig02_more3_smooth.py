import numpy as np
from scipy.stats import norm
import figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(7);K=50;e=np.linspace(-5,5,K+1);e[0]=-np.inf;e[-1]=np.inf
P=np.diff(norm.cdf(e));Q=np.diff(norm.cdf(e,0,1.2));Dtrue=(P*np.log2(P/Q)).sum();print('D true binned',Dtrue,'exact gauss',(np.log(1.2)+(1/1.44-1)/2*-1)/np.log(2) if False else (np.log(1.2)+(1+0)/(2*1.44)-.5)/np.log(2))
def est(N,a,R=2000):
    out=[];inf=0
    for _ in range(R):
        cp=rng.multinomial(N,P);cq=rng.multinomial(N,Q);p=(cp+a)/(N+K*a);q=(cq+a)/(N+K*a)
        with np.errstate(all='ignore'):
            m=p>0;v=(p[m]*np.log2(p[m]/q[m])).sum()
        if not np.isfinite(v):inf+=1
        else:out.append(v)
    return inf/R,np.mean(out) if out else np.nan,np.std(out) if out else np.nan
N=1000
for a in (0,0.01,0.1,0.5,1):print(N,a,est(N,a))
Ns=[100,200,500,1000,2000,5000,10000];pinf=[est(n,0,600)[0] for n in Ns];print(pinf)
al=[0.01,0.03,0.1,0.3,0.5,1,2];r=[est(N,a,1000) for a in al];m=np.array([x[1] for x in r]);s=np.array([x[2] for x in r])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].semilogx(Ns,pinf,'ko-',ms=3);ax[0].set_xlabel('samples per data set $N$');ax[0].set_ylabel('P($\\hat D=\\infty$)')
ax[1].errorbar(al,m,yerr=s,fmt='rs--',ms=4,capsize=2,label='smoothed estimate (mean $\\pm$ s.d.)');ax[1].axhline(Dtrue,color='k',label='true value');ax[1].set_xscale('log');ax[1].set_xlabel('pseudo-count $\\alpha$ per bin');ax[1].set_ylabel('estimate of $D$ (bits)');ax[1].legend(fontsize=8)
fig.tight_layout();fs.save(fig,'ch02_more3_smooth',params=dict(K=K,N=N))
