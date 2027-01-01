from figstyle import *
from scipy.stats import binom
p=0.1; delta=0.2; eps=delta/np.log2((1-p)/p); print('eps',eps)
def D(a,b): return a*np.log(a/b)+(1-a)*np.log((1-a)/(1-b))
ns=np.arange(10,1201,10)
ex=[];
for n in ns:
    lo=int(np.ceil(n*(p-eps)-1e-9)); hi=int(np.floor(n*(p+eps)+1e-9))
    ex.append(1-(binom.cdf(hi,n,p)-binom.cdf(lo-1,n,p)))
ex=np.array(ex); cheb=p*(1-p)/(ns*eps**2); hoef=2*np.exp(-2*ns*eps**2)
chern=np.exp(-ns*D(p+eps,p))+np.exp(-ns*D(p-eps,p))
for n in (100,500): i=list(ns).index(n); print(n,ex[i],cheb[i],hoef[i],chern[i])
for nm,b in [('ex',ex),('cheb',cheb),('hoef',hoef),('chern',chern)]:
    print(nm,'n for 1e-3',ns[np.argmax(b<1e-3)] if (b<1e-3).any() else None)
print('D+',D(p+eps,p),'D-',D(p-eps,p),'2eps^2',2*eps**2)
fig,ax=plt.subplots(figsize=(4.8,3.1))
ax.semilogy(ns,ex,'k',label='exact'); ax.semilogy(ns,cheb,'r--',label='Chebyshev'); ax.semilogy(ns,hoef,'b-.',label='Hoeffding'); ax.semilogy(ns,chern,'c:',lw=1.8,label='Chernoff (KL exponent)')
ax.set_ylim(1e-12,3); ax.set_xlabel(r'block length $n$'); ax.set_ylabel(r'$\Pr(x^n\ \mathrm{not\ }\delta\mathrm{-typical})$'); ax.legend(fontsize=8,loc='lower left')
fig.tight_layout(); save(fig,'ch01_more2_chernoff',params=dict(p=p,delta=delta))
