import os, sys, numpy as np, networkx as nx, random
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(1);random.seed(1);n=50000;G=nx.barabasi_albert_graph(n,3,seed=1);deg=dict(G.degree());adj={u:list(G[u]) for u in G};nodes=list(G);target=5000
def rw(target,mh=False):
    u=random.choice(nodes);seen=set()
    while len(seen)<target:
        seen.add(u);v=random.choice(adj[u])
        if mh and random.random()>len(adj[u])/len(adj[v]):continue
        u=v
    return seen
S={'true graph':set(nodes),'random node':set(rng.choice(n,target,replace=False).tolist()),'random walk':rw(target),'Metropolis-Hastings walk':rw(target,True)}
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2),gridspec_kw={'wspace':0.5})
for i,(k,s) in enumerate(S.items()):
    d=np.sort([deg[u] for u in s]);y=1-np.arange(len(d))/len(d);ax[0].loglog(d,y,color='krbc'[i],ls=fs.LS[i],label=k)
ax[0].set_xlabel(r'original degree $k$');ax[0].set_ylabel(r'fraction with degree $\geq k$');ax[0].legend(loc='lower left');ax[0].set_title('(a)',loc='left',fontsize=9)
G2=nx.gnp_random_graph(300,0.2,seed=1);E=list(G2.edges);m=len(E);n2=300
def Lap(w):
    L=np.zeros((n2,n2))
    for (a,b),x in zip(E,w):L[a,a]+=x;L[b,b]+=x;L[a,b]-=x;L[b,a]-=x
    return L
L0=Lap(np.ones(m));Lp=np.linalg.pinv(L0);R=np.array([Lp[a,a]+Lp[b,b]-2*Lp[a,b] for a,b in E]);pR=R/R.sum()
xs=rng.standard_normal((n2,200));xs-=xs.mean(0);q0=(xs*(L0@xs)).sum(0)
qs=[1000,2000,4000,8000,16000,32000];er=[];eu=[]
for q in qs:
    e1=[];e2=[]
    for rep in range(5):
        idx=rng.choice(m,size=q,p=pR);w=np.bincount(idx,minlength=m)/(q*pR);e1.append(np.max(np.abs((xs*(Lap(w)@xs)).sum(0)/q0-1)))
        idx=rng.choice(m,size=q);w=np.bincount(idx,minlength=m)/(q/m);e2.append(np.max(np.abs((xs*(Lap(w)@xs)).sum(0)/q0-1)))
    er.append(np.mean(e1));eu.append(np.mean(e2))
ax[1].loglog(qs,er,'r--o',ms=4,label='resistance sampling');ax[1].loglog(qs,eu,'b-.s',ms=4,label='uniform sampling');ax[1].loglog(qs,0.09*np.sqrt(2000/np.array(qs)),'k:',label=r'$\propto q^{-1/2}$')
ax[1].set_xlabel(r'sampled edges $q$');ax[1].set_ylabel(r'max error of $x^{\top}Lx$');ax[1].legend();ax[1].set_title('(b)',loc='left',fontsize=9)
print(dict(zip(qs,zip(np.round(er,3),np.round(eu,3)))))
fs.save(fig,'ch36_gt_sample',params={'BA n=50000 m=3, 10% sample; G(300,0.2) sparsification'})
