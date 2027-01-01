import sys,os;sys.path.insert(0,os.path.dirname(__file__))
import numpy as np,networkx as nx,matplotlib.pyplot as plt,figstyle as fs
W,H=20,10;G=nx.grid_2d_graph(W,H)
wall=[(9,y) for y in range(H) if y not in (4,5)]
G.remove_nodes_from(wall);G.remove_nodes_from([(10,y) for y in range(H) if y not in (4,5)]) if False else None
nodes=list(G);L=nx.laplacian_matrix(G,nodelist=nodes).toarray().astype(float);w,V=np.linalg.eigh(L)
print(w[:6],len(nodes),nx.is_connected(G))
fig,axs=plt.subplots(2,3,figsize=(7.4,3.6))
sel=[1,2,3,4,5,len(w)-1]
xs=np.array([p[0] for p in nodes]);ys=np.array([p[1] for p in nodes])
for ax,k in zip(axs.ravel(),sel):
    v=V[:,k];m=np.abs(v).max();sc=ax.scatter(xs,ys,c=v,s=62,linewidths=0,cmap='coolwarm',vmin=-m,vmax=m,marker='s')
    ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([]);ax.text(0.5,-0.1,'$\\lambda_{%d}=%.3f$'%(k+1,w[k]),transform=ax.transAxes,ha='center',va='top',fontsize=8)
fig.subplots_adjust(hspace=0.35,wspace=0.1)
fs.save(fig,'ch35_gt_modes',params=dict(grid=(W,H),wall='column x=9 removed except y=4,5'))
n1=V[:,1];print('fiedler sign left/right',(n1[xs<9]>0).mean(),(n1[xs>9]>0).mean(),'IPR top',(V[:,-1]**4).sum()*len(nodes))
print('cut size of sign split',nx.cut_size(G,[nodes[i] for i in range(len(nodes)) if V[i,1]>0]),'nodes',sum(V[:,1]>0),sum(V[:,1]<=0))
print('lam values',w[1:6],'zeros in mode 3-5 nodal domains:',[ (nx.number_connected_components(G.subgraph([nodes[i] for i in range(len(nodes)) if V[i,k]>0])),nx.number_connected_components(G.subgraph([nodes[i] for i in range(len(nodes)) if V[i,k]<0]))) for k in range(1,6)])
