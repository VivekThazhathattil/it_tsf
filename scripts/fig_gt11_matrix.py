import os, sys, numpy as np, networkx as nx
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
G=nx.planted_partition_graph(4,15,0.55,0.03,seed=2);n=60;part=np.arange(n)//15
rng=np.random.default_rng(0);perm=rng.permutation(n);Gr=nx.relabel_nodes(G,{i:int(perm[i]) for i in range(n)})
A=nx.to_numpy_array(Gr,nodelist=range(n));inv=np.argsort(perm)
fv=nx.fiedler_vector(Gr,seed=1);order=np.argsort(fv);As=A[np.ix_(order,order)]
comm=np.array([part[np.where(perm==i)[0][0]] for i in range(n)])
fig,ax=plt.subplots(1,3,figsize=(7.4,2.6))
pos=nx.spring_layout(Gr,seed=3,iterations=300);cols=['k','r','b','g']
nx.draw_networkx_edges(Gr,pos,ax=ax[0],width=0.5,edge_color='0.5')
for c in range(4):ax[0].scatter(*zip(*[pos[i] for i in range(n) if comm[i]==c]),s=14,c=cols[c],zorder=3)
ax[0].axis('off');ax[0].set_title('(a)',loc='left',fontsize=9)
for a,M,l in ((ax[1],A,'(b)'),(ax[2],As,'(c)')):
    a.spy(M,markersize=1.6,color='k');a.set_xticks([]);a.set_yticks([]);a.set_title(l,loc='left',fontsize=9)
ax[1].set_xlabel('arbitrary order');ax[2].set_xlabel('Fiedler order')
fs.save(fig,'ch36_gt_matrix',params={'planted partition 4x15, p_in=0.55, p_out=0.03'})
