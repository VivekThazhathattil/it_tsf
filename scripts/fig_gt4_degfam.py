"""CCDF of four degree-distribution families with equal mean degree 6 (N=1e5)."""
import numpy as np, networkx as nx, matplotlib.pyplot as plt, figstyle as fs
rng=np.random.default_rng(1); N=100000; m=3
def ccdf(d):
    k=np.arange(0,d.max()+2); c=np.array([(d>=x).mean() for x in k]); return k,c
er=np.array([x for _,x in nx.fast_gnp_random_graph(N,6/N,seed=1).degree()])
deg=np.zeros(N,int); deg[:m+1]=m
for v in range(m+1,N): deg[rng.choice(v,m,replace=False)]+=1; deg[v]=m
ba=np.array([x for _,x in nx.barabasi_albert_graph(N,m,seed=1).degree()])
ln=np.maximum(1,np.round(np.exp(rng.normal(np.log(6)-0.5,1.0,N)))).astype(int)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for a,logy in zip(ax,[True,False]):
    for d,lab,ls,c in [(er,'Poisson (random graph)','-','k'),(deg,'exponential (random attachment)','--','r'),(ba,'power law (preferential attachment)','-.','b'),(ln,'log-normal','-','g')]:
        k,cc=ccdf(d); a.plot(k[cc>0],cc[cc>0],ls=ls,color=c,label=lab)
    a.set_yscale('log'); a.set_xlabel('$k$'); a.set_ylabel(r'$P(\mathrm{degree}\geq k)$')
    if logy: a.set_xscale('log'); a.set_ylim(1e-5,1.5); a.set_xlim(1,3000)
    else: a.set_xlim(0,60); a.set_ylim(1e-5,1.5)
fig.subplots_adjust(wspace=0.35); h,l=ax[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=2,fontsize=8,bbox_to_anchor=(0.5,-0.2))
fs.save(fig,'ch36_gt_degfam',params=dict(N=N,mean_degree=6))
