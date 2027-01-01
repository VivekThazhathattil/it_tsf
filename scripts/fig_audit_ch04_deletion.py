from figstyle import *
import itertools
d=0.1; nmax=11
def hb(p): return -p*np.log2(p)-(1-p)*np.log2(1-p)
def mi(n,d):
    X=np.array(list(itertools.product([0,1],repeat=n)),dtype=np.int8)         # all 2^n inputs, uniform
    PY={}; HYX=0.0
    for m in range(n+1):                                                      # output length m
        for y in itertools.product([0,1],repeat=m):
            # N[x] = number of ways y embeds in x as a subsequence, by DP over the positions of x
            N=np.zeros((m+1,len(X)))
            N[0]=1
            for j in range(n):
                for i in range(m,0,-1): N[i]+=N[i-1]*(X[:,j]==y[i-1])
            p=N[m]*(1-d)**m*d**(n-m)                                         # P(y|x)
            PY[y]=p
    Py={y:p.mean() for y,p in PY.items()}
    HY=-sum(v*np.log2(v) for v in Py.values() if v>0)
    HYXv=-np.mean([sum(p[k]*np.log2(p[k]) for p in PY.values() if p[k]>0) for k in range(len(X))])
    return HY-HYXv
Ns=np.arange(1,nmax+1); I=np.array([mi(n,d)/n for n in Ns]); print(np.round(I,4))
fig,ax=plt.subplots(figsize=(4.6,3.2))
ax.plot(Ns,I,'ko-',ms=4,label=r'uniform i.i.d. input, $I(X^n;Y)/n$')
ax.axhline(1-d,color='r',ls='--',label=r'upper bound $1-d$ (erasure channel)')
ax.axhline(1-hb(d),color='b',ls='-.',label=r'lower bound $1-h_b(d)$')
ax.set_xlabel(r'block length $n$');ax.set_ylabel(r'bit per transmitted bit')
ax.set_xticks([1,3,5,7,9,11]);ax.set_ylim(0.2,1.0);ax.set_yticks([0.2,0.4,0.6,0.8,1.0]);ax.legend(loc='lower center',fontsize=8)
save(fig,'ch04_audit_deletion',params=dict(d=d,nmax=nmax,input='uniform i.i.d.',method='exact enumeration with subsequence-count DP'))
