import numpy as np, math, re
from scipy import stats
rng=np.random.default_rng(0)
def unit(x): return x/np.linalg.norm(x,axis=-1,keepdims=True)
print("== McNemar power n=870")
n=870;pd,dl=0.10,0.03; b=(pd+dl)/2; c=(pd-dl)/2; rej=0
for _ in range(2000):
    x=rng.multinomial(n,[b,c,1-pd]); rej+=stats.binomtest(x[0],x[0]+x[1],0.5).pvalue<0.05
print("power",rej/2000)
print("== Procrustes / linear map migration")
N,d1,d2=20000,128,256
k=300; cen=unit(rng.normal(size=(k,d1))); X=unit(cen[rng.integers(0,k,N)]+1.2*rng.normal(size=(N,d1))/np.sqrt(d1))
R=rng.normal(size=(d1,d2))/np.sqrt(d1); Y=unit(X@R+0.15*rng.normal(size=(N,d2))/np.sqrt(d2))   # new model: different dim, unknown mixture
qi=rng.integers(0,N,300); Xq=unit(X[qi]+0.5*rng.normal(size=(300,d1))/np.sqrt(d1)); Yq=unit(X[qi]@R+0.5*rng.normal(size=(300,d2))/np.sqrt(d2)+0.15*rng.normal(size=(300,d2))/np.sqrt(d2))
gt=np.argsort(-(Yq@Y.T),axis=1)[:,:10]
def rec(S): return np.mean([len(set(a)&set(g))/10 for a,g in zip(np.argsort(-S,axis=1)[:,:10],gt)])
print("new queries vs OLD index naive (dimension mismatch impossible); dims",d1,d2)
for m in [200,1000,5000]:
    idx=rng.choice(N,m,replace=False); W,*_=np.linalg.lstsq(Y[idx],X[idx],rcond=1e-6)   # map new->old
    print("linear adapter fitted on %d paired docs: recall@10 of mapped new queries on old index vs new-model truth=%.3f"%(m,rec(unit(Yq@W)@X.T)))
print("full re-embed: recall 1.0 by definition; cost: re-embed N docs")
print("== drift detection (Hotelling) on query embeddings")
d=64; base=unit(rng.normal(size=(3000,d)))
for sh in [0.0,0.02,0.05,0.1]:
    new=unit(base[:500]+ sh*np.ones(d)/np.sqrt(d)*math.sqrt(d)/8*1.0)  # small mean shift
    m=500; a=base[2000:2500]; b=new
    diff=a.mean(0)-b.mean(0); S=(np.cov(a.T)+np.cov(b.T))/2*(2/m); T2=diff@np.linalg.pinv(S,rcond=1e-6)@diff
    F=T2*(2*m-d-1)/(d*(2*m-2)); p=stats.f.sf(F,d,2*m-d-1); print("shift %.2f: cos(old mean,new mean)=%.4f, p=%.3g"%(sh,unit(a.mean(0))@unit(b.mean(0)),p))
print("== bilinear adapter fine-tune with InfoNCE")
D=64; sig=8; 
# relevance lives in first 8 dims; remaining 56 dims are large-variance nuisance
def make(n):
    s=rng.normal(size=(n,sig)); q=np.hstack([s+0.3*rng.normal(size=(n,sig)),3*rng.normal(size=(n,D-sig))]); dd=np.hstack([s+0.3*rng.normal(size=(n,sig)),3*rng.normal(size=(n,D-sig))]); return unit(q),unit(dd)
Qtr,Dtr=make(5000); Qte,Dte=make(2000)
def recall(W,Q,Dm,k=10):
    S=(Q@W)@Dm.T; ranks=(S>np.diag(S)[:,None]).sum(1); return np.mean(ranks<k)
W=np.eye(D); print("before: recall@10 of true pair among 2000 candidates: %.3f"%recall(W,Qte,Dte))
tau=0.05;B=256;lr=0.5
for step in range(400):
    i=rng.choice(5000,B,replace=False); q=Qtr[i]; dd=Dtr[i]; S=(q@W)@dd.T/tau; P=np.exp(S-S.max(1,keepdims=True)); P/=P.sum(1,keepdims=True)
    G=P-np.eye(B); gW=q.T@(G@dd)/(tau*B); W-=lr*gW
print("after 400 steps: %.3f"%recall(W,Qte,Dte))
print("== sparse vs dense toy (TF-IDF vs LSA)")
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.decomposition import TruncatedSVD
T=20; V=60; topics=[[f"t{t}w{j}" for j in range(V)] for t in range(T)]
docs=[];ids=[];tp=[]
for i in range(2000):
    t=rng.integers(T); ws=list(rng.choice(topics[t],25)); ident=f"err{i:04d}"; ws.append(ident); docs.append(" ".join(ws)); ids.append(ident); tp.append(t)
tf=TfidfVectorizer(token_pattern=r"\S+").fit(docs); Xs=tf.transform(docs)
lsa=TruncatedSVD(40,random_state=0).fit(Xs); Xd=lsa.transform(Xs); Xd=unit(Xd)
ok_s=ok_d=0;nq=300
for _ in range(nq):
    i=rng.integers(2000); q=ids[i]; qs=tf.transform([q]); ok_s+=np.argmax((Xs@qs.T).toarray())==i; qd=unit(lsa.transform(qs)); ok_d+=np.argmax(Xd@qd.ravel())==i
print("exact-identifier query top-1: sparse %.3f dense(LSA,40d) %.3f"%(ok_s/nq,ok_d/nq))
# paraphrase queries: words from the same topic but disjoint from the doc's words; target = any doc of that topic
ok_s=ok_d=0
for _ in range(nq):
    i=rng.integers(2000); t=tp[i]; dw=set(docs[i].split()); q=" ".join(rng.choice([w for w in topics[t] if w not in dw] or topics[t],6))
    qs=tf.transform([q]); ok_s+=tp[np.argmax((Xs@qs.T).toarray())]==t; qd=unit(lsa.transform(qs)); ok_d+=tp[np.argmax(Xd@qd.ravel())]==t
print("topical query using words that are absent from the target doc: topic-correct top-1 sparse %.3f dense %.3f"%(ok_s/nq,ok_d/nq))
print("== token-budget batcher")
L=np.minimum(512,rng.lognormal(math.log(120),0.8,20000).astype(int)+1)
def pack(lens,maxb,maxtok):
    order=np.argsort(lens); batches=[];cur=[]
    for x in lens[order]:
        nl=max([*cur,x]); 
        if cur and (len(cur)+1>maxb or nl*(len(cur)+1)>maxtok): batches.append(cur);cur=[]
        cur.append(x)
    if cur: batches.append(cur)
    return batches
bs=pack(L,64,16384); pad=sum(max(b)*len(b) for b in bs); real=L.sum()
print("sorted packing: batches %d, padded tokens %d, real tokens %d, waste %.1f%%; max batch tokens %d"%(len(bs),pad,real,100*(pad-real)/pad,max(max(b)*len(b) for b in bs)))
rb=[L[i:i+64] for i in range(0,len(L),64)]; pad2=sum(max(b)*len(b) for b in rb); print("arrival-order fixed 64: padded %d waste %.1f%% max batch tokens %d"%(pad2,100*(pad2-real)/pad2,max(max(b)*len(b) for b in rb)))
print("== graphrag toy")
import networkx as nx
G=nx.planted_partition_graph(6,15,0.5,0.02,seed=1); com=nx.community.louvain_communities(G,seed=1)
print("entities",G.number_of_nodes(),"edges",G.number_of_edges(),"communities",len(com),"sizes",sorted(len(c) for c in com))
print("global question: map-reduce = %d community summaries + 1 reduce = %d LLM calls vs top-k RAG = 1 call"%(len(com),len(com)+1))
print("== HyDE toy: query/doc asymmetry")
d=128;N=100000; topic=unit(rng.normal(size=d)); D_=unit(rng.normal(size=(N,d))); doc=unit(topic+0.5*unit(rng.normal(size=d)))
D_[0]=doc; qoff=unit(rng.normal(size=d))
q=unit(0.45*topic+0.9*qoff)   # question style offset
D_[1:3000]=unit(0.4*qoff+unit(rng.normal(size=(2999,d))))  # question-like distractors (short/FAQ chunks)
rk=lambda v:int((D_@v>D_[0]@v).sum())+1
print("plain query rank of target %d"%rk(q))
for noise in [0.0,0.5,1.0,1.5]:
    h=unit(topic+noise*unit(rng.normal(size=d))); print("hypothetical doc with content noise %.1f: rank of target %d"%(noise,rk(h)))
