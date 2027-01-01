import sys,os;sys.path.insert(0,os.path.dirname(__file__))
import numpy as np,networkx as nx,matplotlib.pyplot as plt,figstyle as fs
n=1000;k=10;ps=np.logspace(-4,0,15);C=[];L=[]
for p in ps:
    c=[];l=[]
    for i in range(5):
        g=nx.connected_watts_strogatz_graph(n,k,p,seed=i,tries=100);c.append(nx.average_clustering(g));l.append(nx.average_shortest_path_length(g))
    C.append(np.mean(c));L.append(np.mean(l))
g0=nx.watts_strogatz_graph(n,k,0);C0=nx.average_clustering(g0);L0=nx.average_shortest_path_length(g0)
print('C0',C0,3*(k-2)/(4*(k-1)),'L0',L0,'approx n/(2k)',n/(2*k))
C=np.array(C);L=np.array(L)
fig,ax=plt.subplots(figsize=(4.8,3.2))
ax.semilogx(ps,C/C0,'ko',mfc='none',label='$C(p)/C(0)$');ax.semilogx(ps,L/L0,'rs',mfc='none',label='$L(p)/L(0)$')
pp=np.logspace(-4,0,100);ax.semilogx(pp,(1-pp)**3,'k--',label='$(1-p)^3$')
ax.set_xlabel('rewiring probability $p$');ax.set_ylabel('relative value');ax.legend(fontsize=8,loc='lower left')
fs.save(fig,'ch36_gt_ws',params=dict(n=n,k=k,runs=5))
for p,c,l in zip(ps,C/C0,L/L0): print(round(p,5),round(c,3),round((1-p)**3,3),round(l,3))
print('L(p=1)',L[-1],'ln n/ln k',np.log(n)/np.log(k))
