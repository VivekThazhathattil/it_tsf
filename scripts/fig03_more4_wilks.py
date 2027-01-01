import numpy as np
from scipy.stats import binom, chi2
import figstyle as fs, matplotlib.pyplot as plt
ln=np.log
def G(k,n,t0):  # 2 ln LR = 2 n D(khat||t0) in nat, Bernoulli
    ph=k/n;d=np.zeros_like(ph);m=(ph>0);d[m]+=ph[m]*ln(ph[m]/t0);m=(ph<1);d[m]+=(1-ph[m])*ln((1-ph[m])/(1-t0));return 2*n*d
crit=chi2.ppf(.95,1);print('chi2_1 95%',crit)
def size(n,t0):
    k=np.arange(n+1);g=G(k,n,t0);return binom.pmf(k,n,t0)[g>crit].sum()
for n,t0 in ((20,.5),(50,.5),(50,.1),(50,.02),(200,.02),(1000,.02)):print('n',n,'theta0',t0,'actual size of nominal 5% test',size(n,t0))
# derivation check: Taylor of D
n=100;t0=.3;k=np.arange(n+1);ph=k/n;exact=G(k,n,t0);quad=n*(ph-t0)**2/(t0*(1-t0));i=np.argmin(abs(k-40));print('k=40 n=100 th0=.3 exact 2nD',exact[i],'Pearson Z^2',quad[i])
# multinomial K=3 simulation
rng=np.random.default_rng(5);P0=np.array([.5,.3,.2]);nn=60;S=200000;c=rng.multinomial(nn,P0,S);ph=c/nn
with np.errstate(all='ignore'):g=2*nn*np.where(c>0,ph*ln(ph/P0),0).sum(1)
print('K=3 n=60: P(2nD>5.991)=',(g>chi2.ppf(.95,2)).mean(),'mean 2nD',g.mean(),'(chi2_2 mean 2)')
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
xs=np.linspace(0,8,300)
for nn_,c_,ls in ((10,'r','--'),(100,'b','-.')):
    gg=np.sort(G(np.arange(nn_+1),nn_,.5));w=binom.pmf(np.arange(nn_+1),nn_,.5)[np.argsort(G(np.arange(nn_+1),nn_,.5))];cdf=np.cumsum(w)
    ax[0].step(gg,cdf,where='post',color=c_,ls=ls,label='exact, $n=%d$'%nn_)
ax[0].plot(xs,chi2.cdf(xs,1),'k-',label='$\\chi^2_1$');ax[0].set_xlim(0,8);ax[0].set_xlabel('$2\\ln\\Lambda=2nD(\\hat\\theta\\|\\theta_0)$');ax[0].set_ylabel('cumulative probability');ax[0].legend(fontsize=8,loc='lower right')
t0s=np.linspace(.01,.5,99)
for n_,c_,ls in ((30,'r','--'),(100,'b','-.'),(1000,'g',':')):ax[1].plot(t0s,[size(n_,t) for t in t0s],color=c_,ls=ls,label='$n=%d$'%n_)
ax[1].axhline(.05,color='k',lw=1,label='nominal $0.05$');ax[1].set_xlabel('null probability $\\theta_0$');ax[1].set_ylabel('actual false-alarm probability');ax[1].set_ylim(0,.12);ax[1].legend(fontsize=7.5,loc='upper right')
fig.tight_layout();fs.save(fig,'ch03_more4_wilks',params=dict(seed=5))
