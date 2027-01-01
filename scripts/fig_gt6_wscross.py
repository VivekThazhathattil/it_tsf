"""S12: Watts-Strogatz path length L(p)/L(0) against p and against the number of shortcuts x=pNK/2 for several N."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, networkx as nx, figstyle as fs
K=10; ps=np.logspace(-4,0,15); Ns=[250,500,1000,2000]; rng=np.random.default_rng(3)
def Lmean(G,ns=25):
    src=rng.choice(G.number_of_nodes(),ns,replace=False); out=[]
    for u in src:
        d=nx.single_source_shortest_path_length(G,int(u)); out.append(sum(d.values())/(len(d)-1))
    return np.mean(out)
fig,ax=fs.plt.subplots(1,2,figsize=(7.4,3.1)); res={}
for N,col,mk,ls in zip(Ns,'kbrg','osd^',['-','--','-.',':']):
    L0=Lmean(nx.watts_strogatz_graph(N,K,0,seed=1),ns=N//10); y=[];c=[]
    for p in ps:
        v=[];cc=[]
        for s in range(3):
            G=nx.watts_strogatz_graph(N,K,p,seed=s); v.append(Lmean(G)); 
            if N==1000: cc.append(nx.average_clustering(G))
        y.append(np.mean(v)/L0); c.append(np.mean(cc) if cc else np.nan)
    y=np.array(y); res[N]=y.tolist()
    ax[0].semilogx(ps,y,mk,color=col,ls=ls,ms=3.5,label=f'$N={N}$'); ax[1].semilogx(ps*N*K/2,y,mk,color=col,ls=ls,ms=3.5)
    if N==1000: C0=nx.average_clustering(nx.watts_strogatz_graph(N,K,0,seed=1)); ax[0].semilogx(ps,np.array(c)/C0,'k:',lw=1.2)
ax[0].set_xlabel('rewiring probability $p$'); ax[0].set_ylabel('$L(p)/L(0)$'); ax[0].legend(loc='lower left')
ax[1].set_xlabel('shortcuts $x=pNK/2$'); ax[1].set_ylabel('$L(p)/L(0)$')
fs.save(fig,'ch36_gt_wscross',params=dict(K=K,Ns=Ns))
