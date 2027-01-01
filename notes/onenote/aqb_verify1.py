# verification for aqb: vector-index / embedding experiments (numpy, sklearn)
import numpy as np, heapq, time
from sklearn.cluster import MiniBatchKMeans, KMeans
rng=np.random.default_rng(0)
def unit(x): return x/np.linalg.norm(x,axis=1,keepdims=True)
def clustered(n,d,k=200,sp=0.9):
    c=unit(rng.normal(size=(k,d))); a=rng.integers(0,k,n)
    return unit(c[a]+sp*rng.normal(size=(n,d))/np.sqrt(d)), c
N,d=30000,64
X,_=clustered(N,d); Q=unit(X[rng.integers(0,N,300)]+0.4*rng.normal(size=(300,d))/np.sqrt(d))
gt=np.argsort(-Q@X.T,axis=1)[:,:10]
def rec(ids): return np.mean([len(set(a)&set(b))/10 for a,b in zip(ids,gt)])
print("== IVF recall vs nprobe")
nl=128; km=MiniBatchKMeans(nl,random_state=0,n_init=3).fit(X); lab=km.labels_; C=unit(km.cluster_centers_)
lists=[np.where(lab==j)[0] for j in range(nl)]
for npb in [1,2,4,8,16,32]:
    ids=[];sc=0
    for q in Q:
        pr=np.argsort(-C@q)[:npb]; cand=np.concatenate([lists[j] for j in pr]); sc+=len(cand)
        ids.append(cand[np.argsort(-X[cand]@q)[:10]])
    print(npb,"recall@10=%.3f scanned=%.3f"%(rec(ids),sc/len(Q)/N))
print("== HNSW-lite: single-layer kNN graph + greedy beam search")
M=12; S=X@X.T; nb=np.argsort(-S,axis=1)[:,1:M+1]
adj=[set(nb[i]) for i in range(N)]
for i in range(N):
    for j in nb[i]: adj[j].add(i)
for i in range(N):
    for j in rng.integers(0,N,2): adj[i].add(j); adj[j].add(i)   # a few random long links
adj=[np.array(list(a)) for a in adj]; del S
def search(q,ef,entry=0):
    visited={entry}; ds=X[entry]@q; cand=[(-ds,entry)]; res=[(ds,entry)]; nd=1
    while cand:
        negd,u=heapq.heappop(cand)
        if -negd<res[0][0] and len(res)>=ef: break
        for v in adj[u]:
            if v in visited: continue
            visited.add(v); s=X[v]@q; nd+=1
            if len(res)<ef or s>res[0][0]:
                heapq.heappush(cand,(-s,v)); heapq.heappush(res,(s,v))
                if len(res)>ef: heapq.heappop(res)
    return [v for s,v in sorted(res,reverse=True)[:10]],nd
for ef in [10,20,40,80,160]:
    out=[search(q,ef) for q in Q]; print(ef,"recall@10=%.3f dist evals=%.0f (%.2f%% of N)"%(rec([o[0] for o in out]),np.mean([o[1] for o in out]),100*np.mean([o[1] for o in out])/N))
for Mv,Nv in [(16,1e6),(16,1e9),(32,1e9)]:
    print("M",Mv,"N",Nv,"levels ~ ln N/ln M=%.2f"%(np.log(Nv)/np.log(Mv)),"graph bytes/vec (2M links*4B)=",2*Mv*4)
print("== PQ with ADC")
d2=64; m=8; ds=d2//m
Xtr=X[:20000]; cb=[]; codes=np.zeros((N,m),dtype=np.uint8)
for j in range(m):
    k=KMeans(256,n_init=1,random_state=0,max_iter=20).fit(Xtr[:,j*ds:(j+1)*ds]); cb.append(k.cluster_centers_); codes[:,j]=k.predict(X[:,j*ds:(j+1)*ds])
ids=[];ids2=[]
for q in Q:
    lut=np.stack([cb[j]@q[j*ds:(j+1)*ds] for j in range(m)])  # 8x256 inner products
    s=lut[np.arange(m)[None,:],codes].sum(1)
    top=np.argsort(-s)[:10]; ids.append(top)
    t100=np.argsort(-s)[:100]; ids2.append(t100[np.argsort(-X[t100]@q)[:10]])
print("PQ m=8x256: bytes/vec",m,"vs float32",d2*4,"ratio",d2*4/m,"recall@10 ADC only=%.3f; ADC top100 + exact rerank=%.3f"%(rec(ids),rec(ids2)))
print("ADC cost per query: table %d mults x... build LUT = 256*%d = %d MACs; scan = N*m = %d lookups vs flat N*d=%d MACs"%(256,d2,256*d2,N*m,N*d2))
print("== Matryoshka toy / JL")
n,D=20000,128
lat=rng.normal(size=(n,D))*np.exp(-np.arange(D)/25)   # variance ordered (like Matryoshka-trained)
R,_=np.linalg.qr(rng.normal(size=(D,D)))
for name,Z in [("ordered",lat),("rotated (no ordering)",lat@R)]:
    Zq=Z[:200]+0.0; base=unit(Z); qs=unit(Z[:200]+0.3*rng.normal(size=(200,D))*np.exp(-np.arange(D)/25)@(R if name!="ordered" else np.eye(D)))
    g=np.argsort(-qs@base.T,axis=1)[:,:10]
    for k in [16,32,64,128]:
        b=unit(Z[:,:k]); qq=unit(qs[:,:k]); t=np.argsort(-qq@b.T,axis=1)[:,:10]
        print(name,k,"recall@10 vs full=%.3f"%np.mean([len(set(a)&set(c))/10 for a,c in zip(t,g)]))
for nn,eps in [(1e6,0.1),(1e6,0.2),(1e9,0.1)]:
    print("JL k >= 4 ln n/(eps^2/2-eps^3/3): n=%g eps=%g -> %d"%(nn,eps,np.ceil(4*np.log(nn)/(eps**2/2-eps**3/3))))
Y=unit(rng.normal(size=(500,768)));
for k in [64,128,256,512]:
    P=rng.normal(size=(768,k))/np.sqrt(k); Z=Y@P; i,j=np.triu_indices(500,1); a=np.linalg.norm(Y[i]-Y[j],axis=1);b=np.linalg.norm(Z[i]-Z[j],axis=1); r=b/a; print("random proj 768->%d: ratio mean %.3f std %.3f"%(k,r.mean(),r.std()))
print("== quantisation int8/binary")
d3=128; Xe=unit(rng.normal(size=(200,d3))); 
Xb,_=clustered(30000,d3,k=300); Qb=unit(Xb[rng.integers(0,30000,200)]+0.4*rng.normal(size=(200,d3))/np.sqrt(d3))
g=np.argsort(-Qb@Xb.T,axis=1)[:,:10]
def r2(t): return np.mean([len(set(a)&set(c))/10 for a,c in zip(t,g)])
sc=np.abs(Xb).max(); X8=np.round(Xb/sc*127).astype(np.int8); q8=np.round(Qb/sc*127)
print("int8 recall@10=%.3f"%r2(np.argsort(-(q8@X8.astype(float).T),axis=1)[:,:10]))
Bx=(Xb>0); Bq=(Qb>0); ham=(Bq[:,None,:]!=Bx[None,:,:]).sum(2) if False else None
hm=np.array([(Bx!=bq).sum(1) for bq in Bq]); t=np.argsort(hm,axis=1)
print("binary only recall@10=%.3f"%r2(t[:,:10]))
for ov in [20,50,100]:
    tt=[]
    for qi in range(200):
        c=t[qi,:ov]; tt.append(c[np.argsort(-Xb[c]@Qb[qi])[:10]])
    print("binary top%d + float rescoring recall@10=%.3f"%(ov,r2(tt)))
print("bytes/vec d=1024: f32 %d, f16 %d, int8 %d, binary %d"%(4096,2048,1024,128))
print("== embedding cache Zipf LRU")
from collections import OrderedDict
U=10**6; w=1/np.arange(1,U+1); w/=w.sum(); req=rng.choice(U,size=1000000,p=w)
for cs in [1000,10000,100000]:
    c=OrderedDict(); h=0
    for r in req:
        if r in c: h+=1; c.move_to_end(r)
        else:
            c[r]=1
            if len(c)>cs: c.popitem(last=False)
    print("cache",cs,"hit rate %.3f"%(h/len(req)))
