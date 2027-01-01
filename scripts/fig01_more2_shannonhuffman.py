from figstyle import *
import heapq, itertools
from scipy.special import gammaln
def huff(pm):
    c=itertools.count(); hp=[(q,next(c),[i]) for i,q in enumerate(pm)]; heapq.heapify(hp); L=np.zeros(len(pm))
    while len(hp)>1:
        q1,_,s1=heapq.heappop(hp); q2,_,s2=heapq.heappop(hp)
        for i in s1+s2: L[i]+=1
        heapq.heappush(hp,(q1+q2,next(c),s1+s2))
    return L
def hb(p): return -(p*np.log2(p)+(1-p)*np.log2(1-p))
def blockpmf(n,p):
    k=np.arange(n+1); return np.repeat(p**k*(1-p)**(n-k),np.round(np.exp(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))).astype(int))
pm=np.array([1/3,1/3,1/4,1/12]); Ls=np.ceil(-np.log2(pm)); Lh=huff(pm); print('Shannon',Ls,pm@Ls,'Huffman',Lh,pm@Lh,'H',-(pm*np.log2(pm)).sum())
p=0.1; print('p=0.1 Shannon',np.ceil(-np.log2([.9,.1])),'EL',.9*np.ceil(-np.log2(.9))+.1*np.ceil(-np.log2(.1)),'H',hb(p))
ps=np.linspace(0.01,0.5,200)
shan=ps*np.ceil(-np.log2(ps))+(1-ps)*np.ceil(-np.log2(1-ps))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(ps,hb(ps),'k',label=r'entropy $h_b(p)$'); ax[0].plot(ps,shan,'r--',label='Shannon code'); ax[0].plot(ps,np.ones_like(ps),'b-.',label='Huffman, one symbol')
ax[0].set_xlabel(r'$p=\Pr(1)$'); ax[0].set_ylabel('bits per symbol'); ax[0].set_ylim(0,1.8); ax[0].legend(fontsize=7.5,loc='lower right')
ns=np.arange(1,15); hn=[];sn=[]
for n in ns:
    q=blockpmf(n,p); hn.append(q@huff(q)/n-hb(p)); sn.append(q@np.ceil(-np.log2(q))/n-hb(p))
    if n in(1,4,8,14): print(n,hn[-1],sn[-1],2/n)
ax[1].semilogy(ns,hn,'k-o',ms=3,label='Huffman on blocks'); ax[1].semilogy(ns,sn,'r--s',ms=3,label='Shannon code on blocks'); ax[1].semilogy(ns,1/ns,'b:',label=r'bound $1/n$ (Shannon)'); ax[1].semilogy(ns,2/ns,'c-.',label=r'arithmetic: $\leq 2/n$')
ax[1].set_xlabel(r'block length $n$'); ax[1].set_ylabel(r'excess over $h_b(0.1)$ [bits]'); ax[1].set_ylim(1e-4,3); ax[1].legend(fontsize=6.5,loc='lower left')
fig.tight_layout(); save(fig,'ch01_more2_shannonhuffman',params=dict(p=p))
