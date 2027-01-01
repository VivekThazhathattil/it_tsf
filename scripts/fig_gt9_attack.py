import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, numpy as np, networkx as nx, random
import matplotlib.pyplot as plt
random.seed(3); N=1000
def gcc(G): return max((len(c) for c in nx.connected_components(G)),default=0)/N
def node_curve(G,mode,fr):
    G=G.copy(); out=[]; rem=0
    if mode=='rand': order=random.sample(list(G.nodes),N)
    if mode=='static': order=sorted(G.nodes,key=lambda v:-G.degree(v))
    for f in fr:
        k=int(round(f*N))
        while rem<k:
            v=max(G.nodes,key=G.degree) if mode=='adapt' else order[rem]
            if v in G: G.remove_node(v)
            rem+=1
        out.append(gcc(G))
    return np.array(out)
def edge_curve(G,mode,fr):
    G=G.copy(); m=G.number_of_edges(); out=[]; rem=0
    if mode=='rand': order=random.sample(list(G.edges),m)
    for f in fr:
        k=int(round(f*m))
        if mode=='rand':
            while rem<k: G.remove_edge(*order[rem]); rem+=1
        else:
            while rem<k:
                eb=nx.edge_betweenness_centrality(G); b=sorted(eb,key=eb.get,reverse=True)[:max(1,min(k-rem,m//60))]
                for e in b: G.remove_edge(*e); rem+=1
        out.append(gcc(G))
    return np.array(out)
nets={'ER':nx.gnm_random_graph(N,3*N,seed=5),'BA':nx.barabasi_albert_graph(N,3,seed=5)}
fr=np.linspace(0,1,41); data={}
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3),sharey=True)
for a,(nm,G) in zip(ax,nets.items()):
    cs=[('random nodes',node_curve(G,'rand',fr)),('degree, static',node_curve(G,'static',fr)),('degree, adaptive',node_curve(G,'adapt',fr)),
        ('random edges',edge_curve(G,'rand',fr)),('edge betweenness',edge_curve(G,'eb',fr))]
    for i,(l,c) in enumerate(cs):
        a.plot(fr,c,color=fs.C['krbcm'[i]],ls=fs.LS[i],label=l); data[nm+l]=c
    a.set_xlabel('fraction of nodes (or edges) removed'); a.text(0.97,0.55,nm,transform=a.transAxes,ha='right')
ax[0].set_ylabel('largest component fraction'); ax[0].legend(loc='lower left')
fig.tight_layout(); fs.save(fig,'ch36_gt_attack',source_data=['simulation: networkx ER(G(n,m)) and BA, N=1000, mean degree 6'],params=dict(N=N))
for k,v in data.items(): print(k,'first f where gcc<0.05:',fr[np.argmax(v<0.05)] if (v<0.05).any() else None, 'gcc at 0.3:',round(float(v[12]),3))
