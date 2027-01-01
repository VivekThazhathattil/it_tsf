import sys,os;sys.path.insert(0,os.path.dirname(__file__))
import numpy as np,networkx as nx,matplotlib.pyplot as plt,figstyle as fs
N=2000
def go(G):
    A=nx.to_numpy_array(G,weight=None);w,v=np.linalg.eigh(A);return w,N*(v**4).sum(0)
w1,i1=go(nx.fast_gnp_random_graph(N,10/N,seed=1));w2,i2=go(nx.barabasi_albert_graph(N,3,seed=1))
fig,ax=plt.subplots(1,2,figsize=(7.2,2.9));ax[0].plot(w1,i1,'k.',ms=2);ax[1].plot(w2,i2,'r.',ms=2)
for a,t in zip(ax,['random graph, mean degree 10','Barabasi--Albert, $m=3$']):
    a.axhline(3,color='b',ls='--',lw=0.8);a.set_yscale('log');a.set_xlabel('eigenvalue $\\lambda$ of $A$');a.set_ylabel('$N\\,\\mathrm{IPR}$');a.text(0.03,0.93,t,transform=a.transAxes,fontsize=8,va='top')
ax[0].set_ylim(0.5,300);ax[1].set_ylim(0.5,300);fig.subplots_adjust(wspace=0.3)
fs.save(fig,'ch35_gt_ipr',params=dict(N=N,seeds=1))
print('median NIPR',np.median(i1),np.median(i2),'top',i1[-1],i2[-1],'frac>10',(i1>10).mean(),(i2>10).mean(),'max',i1.max(),i2.max())
