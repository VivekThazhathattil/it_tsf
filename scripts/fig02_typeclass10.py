from figstyle import *
from math import comb
n,p=10,0.3; k=np.arange(n+1); size=np.array([comb(n,i) for i in k]); ps=p**k*(1-p)**(n-k); pc=size*ps
fig,ax=plt.subplots(1,3,figsize=(8.4,2.7))
ax[0].bar(k,size,color='c',edgecolor='k'); ax[0].set_ylabel('class size $\\binom{10}{k}$'); 
ax[1].semilogy(k,ps,'r-o',ms=4); ax[1].set_ylabel('probability of ONE sequence'); 
ax[2].bar(k,pc,color='b',edgecolor='k'); ax[2].set_ylabel('probability of whole class')
for a in ax: a.set_xlabel('number of ones $k$ (type $\\tau(1)=k/10$)'); a.set_xticks(k)
for a in ax: a.xaxis.label.set_size(8.5)
fig.tight_layout(); save(fig,'ch02_typeclass10',params=dict(n=n,p=p)); print(size,ps,pc,pc.sum())
