import numpy as np, networkx as nx, itertools, math
from scipy.optimize import brentq
np.set_printoptions(precision=4,suppress=True,linewidth=150)
# ER triangle
n=2000
for c in [0.5,1,2]:
    hit=[];tri=[]
    for s in range(200):
        g=nx.fast_gnp_random_graph(n,c/n,seed=s);t=sum(nx.triangles(g).values())/3;tri.append(t);hit.append(t>0)
    print('c',c,'mean tri',np.mean(tri),'c^3/6',c**3/6,'P(tri)',np.mean(hit),1-np.exp(-c**3/6))
# connectivity threshold quick
# Cheeger examples
def cond(g):
    nodes=list(g);best=1e9;vol=2*g.number_of_edges()
    for r in range(1,len(nodes)//2+1):
        for S in itertools.combinations(nodes,r):
            Ss=set(S);cut=nx.cut_size(g,Ss);vs=sum(g.degree(x) for x in S)
            best=min(best,cut/min(vs,vol-vs))
    return best
for name,g in [('C12',nx.cycle_graph(12)),('Q4',nx.hypercube_graph(4)),('C16',nx.cycle_graph(16)),('path8',nx.path_graph(8)),('barbell',nx.barbell_graph(5,0))]:
    g=nx.convert_node_labels_to_integers(g);A=nx.to_numpy_array(g);d=A.sum(1);Ls=np.eye(len(g))-A/np.sqrt(np.outer(d,d));nu=np.linalg.eigvalsh(Ls)[1];ph=cond(g)
    print(name,'nu2',round(nu,4),'phi',round(ph,4),'lower',round(nu/2,4),'upper',round(np.sqrt(2*nu),4))
for nn in [12,16,20]:
    g=nx.cycle_graph(nn);nu=1-np.cos(2*np.pi/nn);print('cycle',nn,'nu2',nu,'phi',2/nn,'sqrt(2nu)',np.sqrt(2*nu),'ratio phi/sqrt(2nu)',(2/nn)/np.sqrt(2*nu))
# Laplacian bounds
rng=np.random.default_rng(5);ok=0
for t in range(200):
    g=nx.gnp_random_graph(20,rng.uniform(.15,.7),seed=int(rng.integers(1e9)))
    if not nx.is_connected(g): continue
    w=np.linalg.eigvalsh(nx.laplacian_matrix(g).toarray().astype(float));dm=max(dict(g.degree()).values())
    ok+= (w[-1]<=2*dm+1e-9) and (w[-1]>=dm+1-1e-9) and (w[1]<=20/19*min(dict(g.degree()).values())+1e-9) and (w[-1]<=20+1e-9)
print('laplacian bounds ok',ok)
# lambda2 <= kappa(G) (vertex connectivity) for non-complete
k=0;cnt=0
for t in range(200):
    g=nx.gnp_random_graph(12,rng.uniform(.2,.6),seed=int(rng.integers(1e9)))
    if not nx.is_connected(g) or g.number_of_edges()==66: continue
    w=np.linalg.eigvalsh(nx.laplacian_matrix(g).toarray().astype(float));cnt+=1;k+= w[1]<=nx.node_connectivity(g)+1e-9
print('lam2<=kappa',k,cnt)
# complement: L(Gc)=nI-J-L(G): eig n - lam
# max-flow example
Gf=nx.DiGraph();Gf.add_edge('s','a',capacity=10);Gf.add_edge('s','b',capacity=5);Gf.add_edge('a','b',capacity=15);Gf.add_edge('a','t',capacity=5);Gf.add_edge('b','t',capacity=10)
fv,fd=nx.maximum_flow(Gf,'s','t');cv,(S,T)=nx.minimum_cut(Gf,'s','t');print('maxflow',fv,fd,'mincut',cv,S,T)
# Modularity
G=nx.karate_club_graph();A=nx.to_numpy_array(G,weight=None);m=A.sum()/2;d=A.sum(1)
part=[ {i for i in G if G.nodes[i]['club']=='Mr. Hi'},{i for i in G if G.nodes[i]['club']=='Officer'}]
print('Q karate club split',nx.community.modularity(G,part,weight=None))
lc=nx.community.louvain_communities(G,seed=1,weight=None);print('Louvain',len(lc),nx.community.modularity(G,lc,weight=None))
B=A-np.outer(d,d)/(2*m);print('B row sums max',abs(B.sum(1)).max(),'top eig',np.linalg.eigvalsh(B)[-1])
w,V=np.linalg.eigh(B);s=np.sign(V[:,-1]);p2=[{i for i in range(34) if s[i]>0},{i for i in range(34) if s[i]<=0}];print('spectral Q',nx.community.modularity(G,p2,weight=None),(len(p2[0]),len(p2[1])), 'Q=s^T B s/(4m)',s@B@s/(4*m))
print('Q all in one',nx.community.modularity(G,[set(G)]),'singletons',nx.community.modularity(G,[{i} for i in G]))
# ring of cliques max Q vs resolution
for nc in [10,30,100]:
    g=nx.ring_of_cliques(nc,5);mm=g.number_of_edges()
    pc=[set(range(5*i,5*i+5)) for i in range(nc)];pm=[set().union(*pc[i:i+2]) for i in range(0,nc,2)]
    print(nc,'cliques: Q cliques',nx.community.modularity(g,pc),'Q merged pairs',nx.community.modularity(g,pm), 'm',mm,'sqrt(2m)',np.sqrt(2*mm))
# modularity max for K_{n} two cliques joined by one edge
# Molloy-Reed
def kappa(pk): 
    k=np.arange(len(pk));return (k*k*pk).sum()/(k*pk).sum()
print('Poisson c=2 kappa',2*1+1-1+0)  # <k^2>/<k> = c+1
print('2-regular kappa',2.0)
# mix: p1=0.5? e.g. p0=0.3 p1=.3 p3=.4
pk=np.array([0.3,0.3,0,0.4]);print('mix <k>',(np.arange(4)*pk).sum(),'kappa',kappa(pk))
pk=np.array([0,0.5,0,0,0.5]);print('p1=.5,p4=.5 kappa',kappa(pk))
# generating function: Poisson c=2 and other
from math import factorial
pk=np.array([0.3,0.3,0.0,0.4]);k=np.arange(4);mean=(k*pk).sum()
G0=lambda x:(pk*x**k).sum();G1=lambda x:(k*pk*x**(k-1)).sum()/mean
u=brentq(lambda x:G1(x)-x,0,0.999999) if kappa(pk)>2 else 1;print('mix u',u,'S',1-G0(u),'G1 prime(1)',((k*(k-1)*pk).sum()/mean))
# fixed point iteration roots: G1(u)=u; also u=1 root
f=lambda x:G1(x)-x;xs=np.linspace(0,1,11);print([round(f(x),3) for x in xs])
# simulate config model
N=200000;rng=np.random.default_rng(1);degs=rng.choice(4,size=N,p=pk)
if degs.sum()%2: degs[0]+=1
g=nx.configuration_model(degs.tolist(),seed=1);g=nx.Graph(g);g.remove_edges_from(nx.selfloop_edges(g))
print('config sim giant',len(max(nx.connected_components(g),key=len))/N)
# poisson c=2 with generating function mean comp size <s> = 1+ c/(1-c) for c<1
c=0.5;print('mean component size c=0.5: 1/(1-c)=',1/(1-c))
Ns=20000;gg=nx.fast_gnp_random_graph(Ns,c/Ns,seed=3);cs=[len(x) for x in nx.connected_components(gg)];print('sim mean comp size (size-biased: sum s^2/ sum s)',sum(s*s for s in cs)/sum(cs))
# component size distribution c=0.5: P(s)= e^{-cs}(cs)^{s-1}/s!
print('P(s=1) theory',np.exp(-c),'sim frac of nodes in size1',cs.count(1)/Ns,'frac of components size1 vs nodes')
