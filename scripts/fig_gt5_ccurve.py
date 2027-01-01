import sys,os;sys.path.insert(0,os.path.dirname(__file__))
import figstyle as fs,networkx as nx,numpy as np,matplotlib.pyplot as plt
from collections import defaultdict
def hier(n):
    G=nx.complete_graph(5);root=0;per=[1,2,3,4]
    for _ in range(n):
        N=G.number_of_nodes();newper=[];H=G.copy()
        for c in range(4):
            off=(c+1)*N;H.add_edges_from((u+off,v+off) for u,v in G.edges());newper+=[p+off for p in per]
        H.add_edges_from((root,p) for p in newper);G=H;per=newper
    return G
G=hier(4);C=nx.clustering(G);d=defaultdict(list)
for v,k in G.degree():d[k].append(C[v])
ks=np.array(sorted(d));cm=np.array([np.mean(d[k]) for k in ks]);N=G.number_of_nodes();kb=2*G.number_of_edges()/N
fig,ax=plt.subplots()
ax.loglog(ks,cm,'ko',mfc='none',label='hierarchical network')
kk=np.logspace(0.5,3.3,50);ax.loglog(kk,3.1/kk,'r--',label=r'$\propto k^{-1}$')
ax.axhline(kb/N,color='b',ls=':',label=r'random graph $\langle k\rangle/N$')
ax.set_xlabel(r'degree $k$');ax.set_ylabel(r'$C(k)$');ax.legend(loc='upper right');ax.set_ylim(1e-4,2)
fs.save(fig,'ch36_gt_ccurve',params=dict(N=N,iterations=4,slope=float(np.polyfit(np.log(ks),np.log(cm),1)[0])))
