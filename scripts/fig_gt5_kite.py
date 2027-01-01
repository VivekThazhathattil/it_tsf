import sys,os;sys.path.insert(0,os.path.dirname(__file__))
import figstyle as fs,networkx as nx,numpy as np,matplotlib.pyplot as plt
K=nx.krackhardt_kite_graph();pos=nx.spring_layout(K,seed=4,k=0.9)
ms=[('degree',nx.degree_centrality),('closeness',nx.closeness_centrality),('betweenness',nx.betweenness_centrality)]
fig,ax=plt.subplots(1,3,figsize=(8.4,2.9))
for a,(nm,f) in zip(ax,ms):
    d=f(K);v=np.array([d[i] for i in K]);top=max(d,key=d.get)
    nx.draw_networkx_edges(K,pos,ax=a,edge_color='0.5',width=1)
    nc=nx.draw_networkx_nodes(K,pos,ax=a,node_color=v,cmap='Greys',node_size=260,edgecolors='k',linewidths=0.8,vmin=-0.7*v.max(),vmax=v.max()*1.05)
    nx.draw_networkx_nodes(K,pos,nodelist=[top],ax=a,node_color='none',node_size=520,edgecolors='r',linewidths=1.8)
    [a.text(pos[i][0],pos[i][1],str(i),ha='center',va='center',fontsize=8,color='w' if d[i]>0.55*v.max() else 'k') for i in K]
    a.set_axis_off();a.text(0.5,-0.02,nm+' (top node %d)'%top,transform=a.transAxes,ha='center',va='top')
for a,t in zip(ax,'abc'): a.text(0.02,0.02,'('+t+')',transform=a.transAxes,va='bottom')
fs.save(fig,'ch36_gt_kite',params=dict(graph='krackhardt_kite',layout_seed=4))
