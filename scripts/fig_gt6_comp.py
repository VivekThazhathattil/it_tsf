"""S11 component-size distribution in G(n,c/n): Borel law, critical s^{-3/2}, dual of supercritical graph."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, networkx as nx, math, figstyle as fs
from scipy.special import gammaln
n=300000
def sizes(c,seed):
    G=nx.fast_gnp_random_graph(n,c/n,seed=seed); return np.array([len(x) for x in nx.connected_components(G)])
def borel(s,c): return np.exp(-c*s+(s-1)*np.log(c*s)-gammaln(s+1))
bins=np.unique(np.round(np.logspace(0,3.3,22)).astype(int))
fig,ax=fs.plt.subplots(1,2,figsize=(7.4,3.1)); res={}
for c,col,mk in [(0.8,'b','s'),(1.0,'k','o'),(2.0,'r','^')]:
    S=np.concatenate([sizes(c,s) for s in range(2)])/2.0
    tot=n
    if c>1: big=S.max(); S=S[S<big]; gc=big/n
    # fraction of all nodes in components of size s (per-size), log-binned average
    cnt=np.bincount(S.astype(int),minlength=bins[-1]+1)
    s=np.arange(len(cnt)); frac=cnt*s/n
    xs=list(range(1,13 if c==1 else 61));ys=[frac[i] for i in xs]
    bb=np.unique(np.round(np.logspace(np.log10(13),3.3,14)).astype(int))
    for a,b in (zip(bb[:-1],bb[1:]) if c==1 else []):
        xs.append(np.sqrt(a*(b-1))); ys.append(frac[a:b].sum()/(b-a))
    ys=np.array(ys); ok=ys>0
    ax[0].loglog(np.array(xs)[ok],ys[ok],mk,color=col,ms=4,label=f'$c={c}$')
    ss=np.logspace(0,3.3,200)
    th=borel(ss,c if c<=1 else c*(1-(1-math.exp(-c*0.7968)) ) ) if False else None
    if c<=1: ax[0].loglog(ss,borel(ss,c),color=col,lw=1)
    else:
        u=0.2031879; cd=c*u; ax[0].loglog(ss,u*borel(ss,cd),color=col,lw=1)
    res[c]=dict(frac_small=float(frac.sum()))
ax[0].set_xlabel('component size $s$'); ax[0].set_ylabel('fraction of nodes per size $s$'); ax[0].legend(); ax[0].set_ylim(1e-9,2)
ax[0].loglog(np.logspace(0,3,10),0.4*np.logspace(0,3,10)**-1.5,'k:',lw=0.8)
# panel b: critical window size of largest comp /n^{2/3} for p=(1+lam n^{-1/3})/n
for lam,col,mk in [(-2,'b','s'),(0,'k','o'),(2,'r','^')]:
    ns=[10**3,10**4,10**5,10**6]; y=[]
    for nn in ns:
        v=[]
        for s in range(5):
            G=nx.fast_gnp_random_graph(nn,(1+lam*nn**(-1/3))/nn,seed=s); v.append(max(len(x) for x in nx.connected_components(G)))
        y.append(np.mean(v)/nn**(2/3))
    ax[1].semilogx(ns,y,mk+'-',color=col,ms=4,label=f'$\\lambda={lam}$')
    print(lam,y)
ax[1].set_xlabel('$n$'); ax[1].set_ylabel('largest component $/\\,n^{2/3}$'); ax[1].legend(); ax[1].set_ylim(0,None)
fs.save(fig,'ch35_gt_comp',params=dict(n=n))
