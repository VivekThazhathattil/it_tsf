import numpy as np, time, os, tempfile, hashlib
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_auc_score
from sklearn.cluster import KMeans
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_predict
rng=np.random.default_rng(0)
print("== Q1 point-in-time leakage")
# user spends: label y = churn in next 30 d; feature = purchases in the "last 30 d". Naive join uses value at label time
n=20000; rate=rng.gamma(2,1,n)
past=rng.poisson(rate); fut=rng.poisson(rate)        # latent activity; churn prob falls with future activity
y=(rng.random(n)<np.exp(-0.7*fut)).astype(int)
# leaky feature: window ends 10 days AFTER label time -> includes part of the future
leak=past+rng.binomial(fut,10/30)
for name,f in [("point-in-time",past),("leaky",leak)]:
    X=f[:,None]; Xtr,Xte,ytr,yte=train_test_split(X,y,test_size=.5,random_state=0)
    m=LogisticRegression().fit(Xtr,ytr); print(name,"AUC offline",round(roc_auc_score(yte,m.predict_proba(Xte)[:,1]),3))
# serving: only past available
m=LogisticRegression().fit(leak[:,None],y); print("leaky model, served with past only: AUC",round(roc_auc_score(y,m.predict_proba(past[:,None])[:,1]),3))
print("== Q2 offline AUC gain, online top-k flat")
N=100000; z=rng.normal(size=N); p=1/(1+np.exp(-(z*2-3))); y=rng.random(N)<p
sA=z+0.0
# model B: better ordering only for the bottom 90% (tail), same top 10%
sB=sA.copy(); order=np.argsort(sA); tail=order[:int(.9*N)]
good=np.log(p)-np.log(1-p)   # true logit; improve tail ordering by using true logit rank there
sB[tail]=np.sort(sA[tail])[np.argsort(np.argsort(good[tail]))]  # reassign scores in tail by true-logit rank
thr_=np.sort(sA)[int(.9*N)]; sA2=np.minimum(sA+rng.normal(0,0.6,N),thr_-1e-9); sA2[order[int(.9*N):]]=sA[order[int(.9*N):]]  # make A noisy in tail
sB2=sB
top=lambda s,k=200: np.argsort(-s)[:k]
print("AUC A",round(roc_auc_score(y,sA2),4),"AUC B",round(roc_auc_score(y,sB2),4))
print("top200 overlap",len(set(top(sA2))&set(top(sB2))));print("CTR top-200 A",y[top(sA2)].mean(),"B",y[top(sB2)].mean())
print("== Q3 ETA loss")
T=np.exp(rng.normal(np.log(600),0.35,200000)); 
mean=T.mean(); med=np.median(T); q90=np.quantile(T,.9)
print("mean",mean,"median",med,"q90",q90)
for c in [med,mean,q90]:
    print(round(c,1),"MAE",np.abs(T-c).mean().round(1),"MAPE",(np.abs(T-c)/T).mean().round(3),"P(late>0)",(T>c).mean().round(3))
cs=np.linspace(300,900,601); mape=[(np.abs(T-c)/T).mean() for c in cs]; print("MAPE minimiser",cs[int(np.argmin(mape))])
print("== Q4 ANN recall")
d=64;M=50000;nq=200
cent=rng.normal(size=(200,d)); lab=rng.integers(0,200,M); X=cent[lab]+0.5*rng.normal(size=(M,d)); X/=np.linalg.norm(X,axis=1,keepdims=True)
Q=X[rng.integers(0,M,nq)]+0.15*rng.normal(size=(nq,d))/np.sqrt(d)*8; Q/=np.linalg.norm(Q,axis=1,keepdims=True)
true=np.argmax(Q@X.T,1)
km=KMeans(256,n_init=1,random_state=0).fit(X[::5]); asg=km.predict(X)
cs_=km.cluster_centers_
for nprobe in [1,4,16]:
    hit=0;scan=0
    for i,q in enumerate(Q):
        pr=np.argsort(-(cs_@q))[:nprobe]; idx=np.where(np.isin(asg,pr))[0]; scan+=len(idx)
        hit+= true[i] in idx
    print("nprobe",nprobe,"recall@1",hit/nq,"scan fraction",scan/nq/M)
print("== Q5 noisy labels")
from sklearn.datasets import make_classification
Xc,yc=make_classification(6000,10,n_informative=6,class_sep=1.2,random_state=0)
flip=rng.random(6000)<0.2; yn=np.where(flip,1-yc,yc)
Xtr,Xte,ytr,yte,ftr=Xc[:4000],Xc[4000:],yn[:4000],yc[4000:],flip[:4000]
from sklearn.ensemble import RandomForestClassifier
base=RandomForestClassifier(200,min_samples_leaf=1,random_state=0).fit(Xtr,ytr); print("noisy train acc on clean test",(base.predict(Xte)==yte).mean())
pr=cross_val_predict(RandomForestClassifier(200,min_samples_leaf=5,random_state=0),Xtr,ytr,cv=5,method="predict_proba")
conf=pr[np.arange(4000),ytr]
# confident-learning thresholds: per-class mean self-confidence
t=np.array([conf[ytr==k].mean() for k in (0,1)])
ar=np.arange(4000); sus=(pr[ar,1-ytr]>=t[1-ytr])&(pr[ar,ytr]<t[ytr])
print("flagged",sus.sum(),"precision",ftr[sus].mean().round(3),"recall",(sus&ftr).sum()/ftr.sum())
keep=~sus
f2=RandomForestClassifier(200,min_samples_leaf=1,random_state=0).fit(Xtr[keep],ytr[keep]); print("after drop clean-test acc",(f2.predict(Xte)==yte).mean())
print("== Q6 GBDT knobs")
Xg,yg=make_classification(4000,20,n_informative=5,n_redundant=0,flip_y=0.1,random_state=1)
Xa,Xb,ya,yb=train_test_split(Xg,yg,test_size=.5,random_state=0)
for kw in [dict(max_depth=8,learning_rate=0.3,n_estimators=300,subsample=1.0),dict(max_depth=3,learning_rate=0.05,n_estimators=300,subsample=0.7,min_samples_leaf=20)]:
    g=GradientBoostingClassifier(random_state=0,**kw).fit(Xa,ya)
    te=[roc_auc_score(yb,s) for s in list(g.staged_decision_function(Xb))[::50]]
    print(kw,"train AUC",round(roc_auc_score(ya,g.decision_function(Xa)),3),"test AUC by 50 trees",np.round(te,3))
print("== Q7 annotator fraud")
from scipy.stats import binom, binomtest
# 40 gold tasks, honest accuracy 0.9, cheater 0.65 (LLM pasted, misses guidelines); detection power
for acc in (0.9,0.65):
    k=rng.binomial(40,acc,10000); p=np.array([binomtest(int(x),40,0.85,alternative="less").pvalue for x in np.unique(k)])
    pm=dict(zip(np.unique(k),p)); print(acc,"flag rate at p<0.05",np.mean([pm[x]<.05 for x in k]))
# timing: honest times lognormal; pasted answers time ~ fast
th=np.exp(rng.normal(np.log(90),0.5,5000)); tc=np.exp(rng.normal(np.log(25),0.4,5000))
thr=np.quantile(th,0.01); print("1% honest quantile",thr,"cheater below",(tc<thr).mean())
print("== Q8 fp16")
print("fp16 max",np.finfo(np.float16).max,"min normal",np.finfo(np.float16).tiny,"eps",np.finfo(np.float16).eps, "min subnormal",np.nextafter(np.float16(0),np.float16(1)))
x=np.float16(300); print("exp(11.1)->",np.exp(np.float16(11.1)),"x*x",x*x)
v=np.full(4096,0.1,dtype=np.float16); print("sum fp16 seq",np.cumsum(v,dtype=np.float16)[-1],"true",409.6)
s=np.float16(0)
for a in v: s=np.float16(s+a)
print("python loop fp16 sum",s)
a=rng.normal(0,300,512).astype(np.float16); print("var fp16 of big acts",np.var(a),"fp32",np.var(a.astype(np.float32)))
g=np.float32(1e-8); print("grad 1e-8 in fp16",np.float16(g),"scaled 2^16:",np.float16(g*65536))
lg=np.array([100,101,102],dtype=np.float16); print("naive softmax fp16",np.exp(lg)/np.exp(lg).sum())
print("== Q9 coalescing")
for s in (1,2,4,8,16,32):
    addr=np.arange(32)*s*4; lines=len(np.unique(addr//128)); print("stride",s,"128B lines",lines,"efficiency",round(32*4/(lines*128),3))
print("== Q10 Groq")
for B,p in ((70e9,1),(70e9,2)):
    print("bytes/param",p,"chips for weights",B*p/230e6)
print("== Q11/12 memory")
n=int(8e9); print("8B bf16 GB",n*2/1e9,"init fp32 GB",n*4/1e9)
td=tempfile.mkdtemp(); fn=os.path.join(td,"a.npy"); big=np.lib.format.open_memmap(fn,mode="w+",dtype=np.float32,shape=(200_000_000,)); big[::1000]=1; big.flush(); del big
m=np.load(fn,mmap_mode="r"); t=time.time(); s=float(m[::1000].sum()); print("mmap 800MB file, touched 0.1% :",s,round(time.time()-t,3),"s")
