from figstyle import *
from scipy.stats import binom
from scipy.optimize import minimize_scalar
p0,p1=0.5,0.6
f=lambda l: np.log(p0**l*p1**(1-l)+(1-p0)**l*(1-p1)**(1-l))
r=minimize_scalar(f,bounds=(0,1),method='bounded'); C=-r.fun; print('C nat',C,'lam',r.x)
llr1=np.log(p1/p0); llr0=np.log((1-p1)/(1-p0))
def pe(n):
    k=np.arange(n+1); L=k*llr1+(n-k)*llr0
    d1=L>0
    a=binom.pmf(k,n,p0)[d1].sum(); b=binom.pmf(k,n,p1)[~d1].sum(); return 0.5*(a+b),a,b
ns=np.arange(5,1500,5); P=np.array([pe(n)[0] for n in ns])
print('n for Pe<=1e-3',ns[np.argmax(P<=1e-3)], 'bound n',np.log(0.5/1e-3)/C)
for n in (100,500,1000): print(n,pe(n)[0],0.5*np.exp(-n*C))
fig,ax=plt.subplots(figsize=(4.8,3.1))
ax.semilogy(ns,P,'k',label='exact Bayes error (equal priors)'); ax.semilogy(ns,0.5*np.exp(-C*ns),'r--',label=r'Chernoff bound $0.5\,\mathrm{e}^{-nC}$')
ax.semilogy(ns,0.5*np.exp(-C*ns)/np.sqrt(ns),'b-.',label=r'bound$/\sqrt{n}$ (shape of the true error)')
ax.axhline(1e-3,color='0.5',ls=':'); ax.set_xlabel(r'number of samples $n$'); ax.set_ylabel('error probability'); ax.set_ylim(1e-8,1); ax.legend(fontsize=8,loc='lower left')
fig.tight_layout(); save(fig,'ch03_more_nsamples',params=dict(p0=p0,p1=p1))
