import heapq, itertools, numpy as np
from scipy.stats import norm
import figstyle as fs, matplotlib.pyplot as plt
def huff(p):
    c=itertools.count(); h=[(q,next(c),[i]) for i,q in enumerate(p)]; heapq.heapify(h); L=[0]*len(p)
    while len(h)>1:
        a=heapq.heappop(h); b=heapq.heappop(h)
        for i in a[2]+b[2]: L[i]+=1
        heapq.heappush(h,(a[0]+b[0],next(c),a[2]+b[2]))
    return L
e=np.array([-np.inf,-1.5,-.5,.5,1.5,np.inf]); p=np.diff(norm.cdf(e)); L=huff(p)
H=-(p*np.log2(p)).sum(); Lb=(p*L).sum()
print('p',p.round(4),'H',H,'L',L,'Lbar',Lb,'red',Lb-H,'eff',H/Lb)
# pairs
pp=np.outer(p,p).ravel(); L2=huff(pp); L2b=(pp*L2).sum()/2; print('pair rate',L2b,'red/sym',L2b-H, 'maxlen',max(L2),'n sym',len(pp))
print('shannon lens',np.ceil(-np.log2(p)),'ideal',(-np.log2(p)).round(3),'dyadic ?',2.0**-np.array(L))
lev=np.arange(-2,3)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].bar(lev,p,color='0.8',edgecolor='k',width=0.8); ax[0].set_xlabel('quantised level $q$ (units of $\\Delta=\\sigma$)'); ax[0].set_ylabel('probability $P(q)$')
ax[1].plot(lev,-np.log2(p),'ko-',label=r'ideal length $\log_2\frac{1}{P}$'); ax[1].plot(lev,L,'rs--',label='Huffman length'); ax[1].plot(lev,np.ceil(-np.log2(p)),'b^-.',label='Shannon length')
ax[1].set_xlabel('quantised level $q$'); ax[1].set_ylabel('codeword length (bits)'); ax[1].legend(); ax[1].set_ylim(0,5)
fig.tight_layout();fs.save(fig,'ch01_more3_huffman',params=dict(thresholds=list(e[1:-1])))
