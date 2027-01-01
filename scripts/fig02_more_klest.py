from figstyle import *
from scipy.stats import norm
rng=np.random.default_rng(7); M=40; ed=np.linspace(-8,8,M+1)
P=np.diff(norm.cdf(ed,0,1)); Q=np.diff(norm.cdf(ed,0.6,1.5)); P/=P.sum(); Q/=Q.sum()
Dtrue=(P*np.log(P/Q)).sum(); print('true binned D (nat)',Dtrue)
def est(N,alpha,R=400):
    out=[];inf=0
    for _ in range(R):
        cp=rng.multinomial(N,P); cq=rng.multinomial(N,Q)
        if alpha==0:
            if np.any((cp>0)&(cq==0)): inf+=1; continue
        qp=(cp+alpha)/(N+alpha*M); qq=(cq+alpha)/(N+alpha*M); m=qp>0
        out.append((qp[m]*np.log(qp[m]/qq[m])).sum())
    return np.mean(out) if out else np.nan,inf/R
Ns=np.array([30,100,300,1000,3000,10000,30000])
r0=[est(N,0) for N in Ns]; r1=[est(N,0.5) for N in Ns]
for N,a,b in zip(Ns,r0,r1): print(N,a,b)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].semilogx(Ns,[a[0] for a in r0],'k',marker='o',ms=3,label=r'plug-in ($\alpha=0$, finite cases)'); ax[0].semilogx(Ns,[a[0] for a in r1],'r',ls='--',marker='s',ms=3,label=r'pseudo-count $\alpha=0.5$')
ax[0].axhline(Dtrue,color='b',ls=':',label=r'true binned $D$'); ax[0].set_xlabel(r'samples $N$ from each of $P$ and $Q$'); ax[0].set_ylabel(r'estimate of $D(P\|Q)$ [nat]'); ax[0].legend(fontsize=7.5,loc='upper right')
ax[1].semilogx(Ns,[a[1] for a in r0],'k',marker='o',ms=3); ax[1].set_xlabel(r'samples $N$ from each of $P$ and $Q$'); ax[1].set_ylabel(r'fraction of runs with $\hat D=\infty$')
fig.tight_layout(); save(fig,'ch02_more_klest',params=dict(M=M,reps=400,seed=7))
