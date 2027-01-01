import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, numpy as np, networkx as nx, random, math
import matplotlib.pyplot as plt
random.seed(1); N=2000
def tc_bethe(G):
    k=np.array([d for _,d in G.degree()]); kap=(k**2).mean()/k.mean(); return 1/np.arctanh(1/(kap-1)), kap
def metro(adj,T,sweeps=300,burn=100):
    n=len(adj); s=[random.choice((-1,1)) for _ in range(n)]
    s=[1]*n; ms=[]; w={dE:math.exp(-dE/T) for dE in range(0,2*max(len(a) for a in adj)*2+1)}
    for sw in range(sweeps):
        for _ in range(n):
            i=random.randrange(n); h=0
            for j in adj[i]: h+=s[j]
            dE=2*s[i]*h
            if dE<=0 or random.random()<math.exp(-dE/T): s[i]=-s[i]
        if sw>=burn: ms.append(abs(sum(s))/n)
    return np.mean(ms)
G=nx.gnm_random_graph(N,2*N,seed=1); G=nx.convert_node_labels_to_integers(G.subgraph(max(nx.connected_components(G),key=len))); adj=[list(G[v]) for v in G]
tb,kap=tc_bethe(G); km=np.mean([len(a) for a in adj]); print('Tc tree',tb,'kappa',kap,'<k>',km,'n',len(adj))
Ts=np.linspace(2.0,6.0,21); m=[metro(adj,T,400,150) for T in Ts]; print([round(float(x),3) for x in m])
fig,ax=plt.subplots(figsize=(5.2,3.4)); ax.plot(Ts,m,'ko-',ms=3,label='Metropolis simulation')
ax.axvline(tb,color='r',ls='--',label='tree-like theory $T_c$'); ax.axvline(kap,color='b',ls='-.',label=r'annealed mean field $\langle k^2\rangle/\langle k\rangle$'); ax.axvline(km,color='c',ls=':',label=r'homogeneous mean field $\langle k\rangle$')
ax.set_xlabel('temperature $T$ ($J=k_B=1$)'); ax.set_ylabel('$\\langle |m|\\rangle$'); ax.legend(loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=2,fontsize=7.5); fig.tight_layout()
fs.save(fig,'ch36_gt_ising',source_data=['simulation: Metropolis Ising on G(n,m), N=2000, mean degree 4 (largest component)'],params=dict(N=N,sweeps=400,burn=150))
