import numpy as np
from sklearn.cluster import MiniBatchKMeans
rng=np.random.default_rng(1)
def unit(x): return x/np.linalg.norm(x,axis=1,keepdims=True)
N,d,k=30000,64,200
c=unit(rng.normal(size=(k,d))); a=rng.integers(0,k,N)
X=unit(c[a]+2.0*rng.normal(size=(N,d))/np.sqrt(d)); Q=unit(X[rng.integers(0,N,300)]+0.7*rng.normal(size=(300,d))/np.sqrt(d))
gt=np.argsort(-Q@X.T,axis=1)[:,:10]
nl=128; km=MiniBatchKMeans(nl,random_state=0,n_init=3).fit(X); lab=km.labels_; C=unit(km.cluster_centers_)
lists=[np.where(lab==j)[0] for j in range(nl)]
for npb in [1,2,4,8,16,32,64]:
    ids=[];sc=0
    for q in Q:
        pr=np.argsort(-C@q)[:npb]; cand=np.concatenate([lists[j] for j in pr]); sc+=len(cand)
        ids.append(cand[np.argsort(-X[cand]@q)[:10]])
    r=np.mean([len(set(x)&set(y))/10 for x,y in zip(ids,gt)]); print(npb,"recall@10=%.3f scanned=%.3f"%(r,sc/len(Q)/N))
