import numpy as np, networkx as nx, matplotlib.pyplot as plt, figstyle as fs
rng=np.random.default_rng(3); N=150
P=rng.random((N,2)); D=np.linalg.norm(P[:,None]-P[None],axis=2)
W=np.exp(-D/0.12)*(1+0.5*rng.random((N,N))); W=np.triu(W,1); iu=np.triu_indices(N,1); w=W[iu]; order=np.argsort(-w)
dens=np.array([0.01,0.015,0.02,0.03,0.04,0.06,0.08,0.12,0.2,0.35,0.6,1.0]); M=len(w)
out=[]
for d in dens:
    m=int(round(d*M)); G=nx.Graph(); G.add_nodes_from(range(N))
    G.add_edges_from(zip(iu[0][order[:m]],iu[1][order[:m]]))
    gc=G.subgraph(max(nx.connected_components(G),key=len)); L=nx.average_shortest_path_length(gc) if len(gc)>1 else np.nan
    eff=nx.global_efficiency(G); out.append((d,len(gc)/N,L,eff))
out=np.array(out); print(np.round(out,3))
fig,ax=plt.subplots(1,3,figsize=(10.5,3.1))
ax[0].semilogx(out[:,0],out[:,2],'ko-'); ax[0].set_ylabel(r'path length $L$ (hops)')
ax[1].semilogx(out[:,0],out[:,1],'rs--'); ax[1].set_ylabel('giant-component fraction')
ax[2].semilogx(out[:,0],out[:,3],'bo-.'); ax[2].set_ylabel('global efficiency $E$ (mean of $1/d_{ij}$)')
for q in ax: q.set_xlabel(r'link density kept $\rho$')
fig.subplots_adjust(wspace=0.35)
fs.save(fig,'ch36_ps_thresh',params=dict(N=N,seed=3,weights='exp(-d/0.12)*(1+0.5 U)'))
