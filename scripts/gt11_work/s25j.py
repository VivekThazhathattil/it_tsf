import numpy as np, networkx as nx, itertools, math
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
G=nx.karate_club_graph();n=34;A=nx.to_numpy_array(G);y=np.array([0 if G.nodes[i]['club']=='Mr. Hi' else 1 for i in range(n)])
# aggregator multisets
m1=[1,1,2,2];m2=[1,2];print('mean',np.mean(m1),np.mean(m2),'max',max(m1),max(m2),'sum',sum(m1),sum(m2))
m3=[1,3];m4=[2,2];print('sum',sum(m3),sum(m4),'mean',np.mean(m3),np.mean(m4),'max',max(m3),max(m4))
# label propagation on karate with two labelled nodes 0 and 33
D=A.sum(1);P=A/D[:,None];lab=np.zeros((n,2));lab[0,0]=1;lab[33,1]=1;F=lab.copy();mask=np.zeros(n,bool);mask[[0,33]]=True
for _ in range(500):
    F=P@F;F[mask]=lab[mask]
pred=F.argmax(1);print('label propagation accuracy with 2 seeds',(pred==y).mean(),'errors',[i for i in range(n) if pred[i]!=y[i]])
# spectral embedding
L=np.diag(D)-A;Ls=np.eye(n)-A/np.sqrt(np.outer(D,D));w,V=np.linalg.eigh(Ls);emb_s=V[:,1:3]/np.sqrt(D)[:,None]
ps=KMeans(2,n_init=10,random_state=0).fit_predict(emb_s[:,:1]);print('spectral (Fiedler of normalised) ARI',adjusted_rand_score(y,ps),'acc',max((ps==y).mean(),(ps!=y).mean()))
# NetMF DeepWalk matrix
def netmf(T,b=1,d=2):
    vol=A.sum();M=sum(np.linalg.matrix_power(P,r) for r in range(1,T+1))/T
    M=vol/b*M@np.diag(1/D);Ml=np.log(np.maximum(M,1))
    U,S,Vt=np.linalg.svd(Ml);return U[:,:d]*np.sqrt(S[:d]),Ml
for T in (1,3,10):
    E,Ml=netmf(T);pk=KMeans(2,n_init=10,random_state=0).fit_predict(E[:,:2]);print('NetMF T',T,'ARI',round(adjusted_rand_score(y,pk),3),'sing vals',np.round(np.linalg.svd(Ml)[1][:4],2))
# node2vec transition probabilities: walker moved t->v, next from v: weights 1/p back, 1 if common nb of t, 1/q otherwise
def n2v(G,t,v,p,q):
    w={}
    for x in G[v]:
        w[x]=1/p if x==t else (1.0 if G.has_edge(t,x) else 1/q)
    s=sum(w.values());return {x:round(a/s,3) for x,a in w.items()}
H=nx.Graph([(0,1),(1,2),(1,3),(1,4),(0,2),(4,5)]);print('node2vec t=0,v=1 neighbours',list(H[1]),'p=0.25,q=4',n2v(H,0,1,0.25,4),'p=4,q=0.25',n2v(H,0,1,4,0.25),'p=q=1',n2v(H,0,1,1,1))
# adjacency rank / dot-product embedding dimension
for name,Gx in (('path20',nx.path_graph(20)),('cycle20',nx.cycle_graph(20)),('cycle21',nx.cycle_graph(21)),('star20',nx.star_graph(19)),('K20',nx.complete_graph(20)),('perfect matching 20',nx.Graph([(2*i,2*i+1) for i in range(10)])),('Petersen',nx.petersen_graph()),('K10,10',nx.complete_bipartite_graph(10,10)),('hypercube Q5',nx.convert_node_labels_to_integers(nx.hypercube_graph(5)))):
    print(name,'rank A',np.linalg.matrix_rank(nx.to_numpy_array(Gx)),'n',len(Gx))
# equivariance and automorphism
rg=np.random.default_rng(0);Wt=rg.standard_normal((3,3));X=rg.standard_normal((n,3))
At=A+np.eye(n);Dt=At.sum(1);Ah=At/np.sqrt(np.outer(Dt,Dt));layer=lambda Ah,X:np.maximum(Ah@X@Wt,0)
perm=rg.permutation(n);Pm=np.eye(n)[perm];print('equivariance error',np.abs(layer(Pm@Ah@Pm.T,Pm@X)-Pm@layer(Ah,X)).max())
# automorphic nodes same embedding: star leaves
S=nx.star_graph(4);As=nx.to_numpy_array(S);Xs=np.ones((5,3));As1=As+np.eye(5);Ds=As1.sum(1);Ahs=As1/np.sqrt(np.outer(Ds,Ds));h=layer(Ahs,Xs);h=layer(Ahs,h);print('GCN 2 layers on star leaves identical',np.allclose(h[1],h[2]),np.allclose(h[3],h[4]))
# explanation by walks: linear 2-layer GCN prediction for node 0 of karate is sum over walks
Ahk=Ah;W=rg.standard_normal(3);x=X@W;pred0=(Ahk@Ahk@x)[0]
contrib=np.array([ (Ahk@Ahk)[0,j]*x[j] for j in range(n)]);print('prediction',pred0,'sum contributions',contrib.sum(),'top sources',np.argsort(-np.abs(contrib))[:4],np.round(np.sort(-np.abs(contrib))[:4],3),'nodes within 2 hops',int(((A+A@A)[0]>0).sum()))
# leave-one-edge-out for node 0
Ap=A.copy();print('edge masking: effect of removing edge (0,1) on pred', end=' ')
A2=A.copy();A2[0,1]=A2[1,0]=0;B=A2+np.eye(n);Dd=B.sum(1);A2h=B/np.sqrt(np.outer(Dd,Dd));print((A2h@A2h@x)[0]-pred0)
# link prediction leakage: AUC of common neighbours with edges removed
rng=np.random.default_rng(1);E=list(G.edges);rng.shuffle(E);test=E[:15];Gtr=G.copy();Gtr.remove_edges_from(test)
nonE=[e for e in itertools.combinations(range(n),2) if not G.has_edge(*e)];neg=[nonE[i] for i in rng.choice(len(nonE),15,replace=False)]
def cn(Gx,u,v):return len(list(nx.common_neighbors(Gx,u,v)))
def auc(Gx):
    pos=[cn(Gx,*e) for e in test];ng=[cn(Gx,*e) for e in neg];return np.mean([(p>q)+0.5*(p==q) for p in pos for q in ng])
print('AUC common neighbours test edges removed',auc(Gtr),'LEAKAGE (edges left in graph)',auc(G))
