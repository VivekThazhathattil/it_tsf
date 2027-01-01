import os, sys, numpy as np, networkx as nx, math
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
G=nx.dodecahedral_graph();ok,emb=nx.check_planarity(G);seen=set();fl=[]
for u,v in emb.edges():
    if (u,v) in seen:continue
    fl.append(emb.traverse_face(u,v,mark_half_edges=seen))
outer=fl[0];pos={u:np.array([math.cos(2*math.pi*i/5),math.sin(2*math.pi*i/5)]) for i,u in enumerate(outer)}
inner=[u for u in G if u not in outer];idx={u:i for i,u in enumerate(inner)};A=np.zeros((15,15));b=np.zeros((15,2))
for u in inner:
    A[idx[u],idx[u]]=G.degree(u)
    for v in G[u]:
        if v in idx:A[idx[u],idx[v]]-=1
        else:b[idx[u]]+=pos[v]
X=np.linalg.solve(A,b)
for u in inner:pos[u]=X[idx[u]]
sp=nx.spectral_layout(G)
fig,ax=plt.subplots(1,2,figsize=(6.2,3.0))
for a,p,l,c in ((ax[0],sp,'(a) spectral: eigenvectors 2, 3','r'),(ax[1],pos,'(b) Tutte: outer face pinned','b')):
    nx.draw(G,p,ax=a,node_size=18,node_color='k',edge_color=c,width=0.9);a.set_xlabel(l);a.set_aspect('equal')
fs.save(fig,'ch36_gt_tutte',params={'dodecahedral graph'})
