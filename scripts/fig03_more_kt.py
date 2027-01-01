from figstyle import *
from scipy.special import gammaln
from scipy.stats import binom
def Lkt(n,k): return -(gammaln(k+.5)+gammaln(n-k+.5)-gammaln(.5)-gammaln(.5)-gammaln(n+1)+gammaln(1))/np.log(2)*(1) 
def lkt(n,k): return -(gammaln(k+.5)+gammaln(n-k+.5)-2*gammaln(.5)-gammaln(n+1)+gammaln(1))/np.log(2)
# KT: P = Gamma(k+1/2)Gamma(n-k+1/2)/(Gamma(1/2)^2 Gamma(n+1)) with Gamma(1/2)^2=pi
def nh(n,k):
    p=k/n; 
    with np.errstate(all='ignore'): return n*np.nan_to_num(-(p*np.log2(p)+(1-p)*np.log2(1-p)))
ns=np.unique(np.logspace(1,4,40).astype(int)); worst=[];avg=[];zero=[];mid=[]
for n in ns:
    k=np.arange(n+1); R=lkt(n,k)-nh(n,k); worst.append(R.max()); zero.append(R[0]); avg.append((binom.pmf(k,n,0.1)*R).sum()); mid.append(R[int(round(0.1*n))])
worst=np.array(worst);avg=np.array(avg)
for n in (10,100,1000,10000):
    i=list(ns).index(n) if n in ns else np.argmin(abs(ns-n)); print(ns[i],'worst',worst[i],'k=0',zero[i],'avg theta=.1',avg[i],'0.5log2 n+.325',0.5*np.log2(ns[i])+0.5*np.log2(np.pi/2),'0.5log2 n+1',0.5*np.log2(ns[i])+1)
fig,ax=plt.subplots(figsize=(4.8,3.1))
ax.semilogx(ns,worst,'k',marker='o',ms=3,label='worst case over sequences'); ax.semilogx(ns,avg,'r',ls='--',marker='s',ms=3,label=r'average, $\theta=0.1$')
ax.semilogx(ns,0.5*np.log2(ns)+1,'b',ls=':',label=r'$0.5\log_2 n+1$'); ax.semilogx(ns,0.5*np.log2(ns)+0.5*np.log2(np.pi/2),'g',ls='-.',label=r'$0.5\log_2 n+0.5\log_2(\pi/2)$')
ax.set_xlabel(r'sequence length $n$'); ax.set_ylabel('extra bits vs. known-$\\theta$ code'); ax.legend(fontsize=8,loc='upper left'); fig.tight_layout(); save(fig,'ch03_more_kt')
