import numpy as np, networkx as nx, warnings, os
os.environ['LOKY_MAX_CPU_COUNT']='4';warnings.filterwarnings('ignore')
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
G=nx.karate_club_graph();n=34;A=nx.to_numpy_array(G);y=np.array([0 if G.nodes[i]['club']=='Mr. Hi' else 1 for i in range(n)]);D=A.sum(1);P=A/D[:,None];vol=A.sum()
for T in (1,3,10):
    M=sum(np.linalg.matrix_power(P,r) for r in range(1,T+1))/T;M=vol*M@np.diag(1/D);Ml=np.log(np.maximum(M,1));U,S,Vt=np.linalg.svd(Ml)
    for d in (2,4,8,16):
        E=U[:,:d]*np.sqrt(S[:d]);E=E/np.linalg.norm(E,axis=1,keepdims=True)
        ari=[adjusted_rand_score(y,KMeans(2,n_init=10,random_state=s).fit_predict(E)) for s in range(5)];print('T',T,'d',d,'ARI mean',round(np.mean(ari),3))
# check word2vec identity: shift matrix equals PMI: M entries = vol/(bT) sum P^r D^-1 ; also symmetric
print('M symmetric (T=3)',np.allclose(vol*(sum(np.linalg.matrix_power(P,r) for r in range(1,4))/3)@np.diag(1/D),(vol*(sum(np.linalg.matrix_power(P,r) for r in range(1,4))/3)@np.diag(1/D)).T))
