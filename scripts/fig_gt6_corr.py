"""S10 correlations: giant component vs fraction removed for BA networks with equal degrees but r=+,0,-; lambda_1."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, networkx as nx, scipy.sparse.linalg as sla, figstyle as fs
rng=np.random.default_rng(7); N,m=4000,2
G0=nx.barabasi_albert_graph(N,m,seed=11)
def rewire(G,sign,nsw=600000):
    G=G.copy(); E=list(G.edges()); d=dict(G.degree()); ne=len(E); es=set(map(frozenset,E)); acc=0
    for _ in range(nsw):
        i,j=rng.integers(ne,size=2)
        if i==j: continue
        a,b=E[i]; c,e=E[j]
        if rng.random()<.5: c,e=e,c
        if len({a,b,c,e})<4: continue
        if frozenset((a,e)) in es or frozenset((c,b)) in es: continue
        dl=d[a]*d[e]+d[c]*d[b]-d[a]*d[b]-d[c]*d[e]
        if sign*dl>0:
            es-={frozenset((a,b)),frozenset((c,e))}; es|={frozenset((a,e)),frozenset((c,b))}; E[i]=(a,e); E[j]=(c,b); acc+=1
    H=nx.Graph(); H.add_nodes_from(G); H.add_edges_from(E); return H
nets={'$r=+$':rewire(G0,+1),'$r\\approx0$':G0,'$r=-$':rewire(G0,-1)}
def gcc_curve(G,fr,mode,reps=6):
    out=[]
    for f in fr:
        v=[]
        for _ in range(reps if mode=='rand' else 1):
            nodes=list(G)
            if mode=='rand': rem=set(rng.choice(N,int(f*N),replace=False))
            else: rem=set(sorted(nodes,key=lambda x:-G.degree(x))[:int(f*N)])
            H=G.subgraph([x for x in nodes if x not in rem])
            v.append(max((len(c) for c in nx.connected_components(H)),default=0)/N)
        out.append(np.mean(v))
    return np.array(out)
fr=np.linspace(0,0.9,19); frt=np.linspace(0,0.25,26)
fig,ax=plt=fs.plt.subplots(1,2,figsize=(7.4,3.1))
info={}
for (lab,G),c,ls in zip(nets.items(),'rkb',['-','--','-.']):
    r=nx.degree_assortativity_coefficient(G); lam=sla.eigsh(nx.to_scipy_sparse_array(G,dtype=float),k=1,which='LA')[0][0]
    info[lab]=(r,lam,sorted(dict(G.degree()).values())[-1]); print(lab,r,lam)
    cr=gcc_curve(G,fr,'rand'); ct=gcc_curve(G,frt,'targ'); print(lab,'rand f=0,0.2,0.5',cr[0],cr[4],cr[10],'targ f=0.05,0.1,0.2',ct[5],ct[10],ct[20])
    ax[0].plot(fr,cr,color=c,ls=ls,marker='o',ms=3,label=f'$r={r:.2f}$, $\\lambda_1={lam:.1f}$')
    ax[1].plot(frt,ct,color=c,ls=ls,marker='o',ms=3)
ax[0].set_xlabel('fraction $f$ removed at random'); ax[0].set_ylabel('largest component / $N$'); ax[0].legend(loc='upper right')
ax[1].set_xlabel('fraction $f$ of hubs removed'); ax[1].set_ylabel('largest component / $N$')
fs.save(fig,'ch36_gt_corr',params=dict(N=N,m=m,info={k:[float(x) for x in v] for k,v in info.items()}))
