import numpy as np, networkx as nx, math, random, json
exec(open('s24a.py').read().split('# disparity filter')[1].split('S=nx.star_graph')[0].replace('def disparity','def disparity') if False else '')
def disparity(G,alpha):
    keep=set()
    for u in G:
        k=G.degree(u)
        if k<2:continue
        s=sum(d['weight'] for _,_,d in G.edges(u,data=True))
        for _,v,d in G.edges(u,data=True):
            if (1-d['weight']/s)**(k-1)<alpha:keep.add(frozenset((u,v)))
    return keep
L=nx.les_miserables_graph()
for a in (0.05,0.2,0.4):
    k=disparity(L,a);H=nx.Graph(list(tuple(e) for e in k));ws=sorted((d['weight'] for _,_,d in L.edges(data=True)),reverse=True);th=ws[len(k)-1]
    T=nx.Graph([(u,v) for u,v,d in L.edges(data=True) if d['weight']>=th])
    print('alpha',a,'disp edges',len(k),'nodes',H.number_of_nodes(),'comps',nx.number_connected_components(H),'| threshold',th,'edges',T.number_of_edges(),'nodes',T.number_of_nodes(),'comps',nx.number_connected_components(T))
# sampling on BA
rng=np.random.default_rng(1);random.seed(1)
n=50000;G=nx.barabasi_albert_graph(n,3,seed=1);deg=dict(G.degree());ks=np.array(list(deg.values()))
print('true <k>',ks.mean(),'<k2>/<k>',(ks**2).mean()/ks.mean(),'kmax',ks.max())
target=int(0.1*n);adj={u:list(G[u]) for u in G};nodes=list(G)
def rw_sample(target,mh=False):
    u=random.choice(nodes);S=[];seen=set()
    while len(seen)<target:
        seen.add(u);S.append(u)
        v=random.choice(adj[u])
        if mh and random.random()>len(adj[u])/len(adj[v]):continue
        u=v
    return S,seen
res={}
S=rng.choice(n,target,replace=False);res['random node']=(list(S),set(S))
ed=list(G.edges);ee=[ed[i] for i in rng.choice(len(ed),target//2,replace=False)];ns={x for e in ee for x in e}
ns=set(list(ns)[:target]);res['random edge (endpoints)']=(list(ns),ns)
res['random walk']=rw_sample(target)
res['MH random walk']=rw_sample(target,True)
bf=[];seen=set()
s0=random.choice(nodes);q=[s0];seen={s0}
while q and len(seen)<target:
    u=q.pop(0)
    for v in adj[u]:
        if v not in seen and len(seen)<target:seen.add(v);q.append(v)
res['snowball BFS']=(list(seen),seen)
out={}
for k,(Sl,Ss) in res.items():
    kd=np.array([deg[u] for u in Sl]);sub=G.subgraph(Ss);ksub=np.array([d for _,d in sub.degree()])
    hh=len(kd)/np.sum(1/kd)
    out[k]=dict(orig_deg_of_sampled=kd.mean(),induced_mean_deg=ksub.mean(),harmonic_est=hh,nuniq=len(Ss),maxdeg=int(kd.max()))
    print(k,{a:round(float(b),3) for a,b in out[k].items()})
json.dump({k:{a:float(b) for a,b in v.items()} for k,v in out.items()},open('sampling.json','w'))
# degree CCDF data
ccdf={}
for k,(Sl,Ss) in res.items():
    sub=G.subgraph(Ss);ccdf[k]=sorted([d for _,d in sub.degree()])
ccdf['true']=sorted(ks)
np.save('sampling_ccdf.npy',np.array([ccdf],dtype=object),allow_pickle=True)
# sparsification
def Lap(n,E,w):
    L=np.zeros((n,n))
    for (a,b),x in zip(E,w):L[a,a]+=x;L[b,b]+=x;L[a,b]-=x;L[b,a]-=x
    return L
def sparsify(n,E,q,p,rg):
    idx=rg.choice(len(E),size=q,p=p);w=np.zeros(len(E))
    for i in idx:w[i]+=1/(q*p[i])
    return w
G2=nx.gnp_random_graph(300,0.2,seed=1);E=list(G2.edges);m=len(E);n2=300
L0=Lap(n2,E,np.ones(m));Lp=np.linalg.pinv(L0)
R=np.array([Lp[a,a]+Lp[b,b]-2*Lp[a,b] for a,b in E]);print('sum R',R.sum(),'n-1',n2-1,'m',m)
pR=R/R.sum()
xs=rng.standard_normal((n2,200));xs-=xs.mean(0)
q0=(xs*(L0@xs)).sum(0)
for q in (2000,4000,8000,16000):
    errs=[]
    for rep in range(5):
        w=sparsify(n2,E,q,pR,rng);Ls=Lap(n2,E,w);qs=(xs*(Ls@xs)).sum(0);errs.append(np.max(np.abs(qs/q0-1)))
    kept=len(set(rng.choice(m,size=q,p=pR)))
    print('q',q,'kept distinct',kept,'of',m,'max rel err quadratic form over 200 random x',round(np.mean(errs),3))
# dumbbell
D=nx.barbell_graph(30,0);ED=list(D.edges);Ld=Lap(60,ED,np.ones(len(ED)));wd=np.linalg.eigvalsh(Ld)[1]
Lpd=np.linalg.pinv(Ld);Rd=np.array([Lpd[a,a]+Lpd[b,b]-2*Lpd[a,b] for a,b in ED]);br=[i for i,(a,b) in enumerate(ED) if a<30<=b][0]
print('dumbbell m',len(ED),'lambda2',wd,'R bridge',Rd[br],'R typical',np.median(Rd),'sumR',Rd.sum())
disc=0;res_l2=[];res_l2u=[]
for rep in range(200):
    keep=rng.random(len(ED))<0.5;disc+=0 if keep[br] else 1
    w=np.where(keep,2.0,0);res_l2u.append(np.linalg.eigvalsh(Lap(60,ED,w))[1])
pd_=Rd/Rd.sum()
for rep in range(200):
    w=sparsify(60,ED,200,pd_,rng);res_l2.append(np.linalg.eigvalsh(Lap(60,ED,w))[1])
print('uniform p=0.5: bridge lost in',disc/200,'mean lambda2',np.mean(res_l2u),'(lambda2=0 when cut)','| resistance sampling q=200 (',200/len(ED),'per edge) mean lambda2',np.mean(res_l2),'min',np.min(res_l2),'edges',len(ED))
