# aqh verification part 3: classical ML / ranking / ads
import numpy as np, math
from scipy.stats import kendalltau, spearmanr
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(2)
print("== S7 carry lookahead check")
N=200000;a=rng.integers(0,10,(N,12));b=rng.integers(0,10,(N,12))  # index0 = units
s=a+b; need=np.zeros(N,int)
# for output digit 10, number of lower digits inspected until decisive (s>=10 gen or s<=8 kill)
for i in range(N): pass
dec=(s!=9)  # decisive
cnt=np.zeros(11)
first=np.argmax(dec[:,9::-1],axis=1) # run of propagates directly below digit 10 (positions 9,8,...)
for r in range(0,6): print("P(propagate run >=%d just below a digit)"%r,(first>=r).mean(),"theory",0.1**r)
print("== S14 accuracy 1 loss bound")
for K in [2,10,1000]:
    z=rng.normal(0,3,(200000,K)); 
    y=z.argmax(1); lse=np.log(np.exp(z-z.max(1,keepdims=True)).sum(1))+z.max(1); loss=lse-z[np.arange(len(z)),y]
    print(K,"max loss among correct",loss.max(),"ln K",math.log(K),"min",loss.min())
print("== S15 aliased corridor")
def J(p):
    A=np.array([[1-(1-p),-p,0],[-p,1,-(1-p)],[0,-(1-p),1]]) # V1(1-(1-p)) - pV2 = -1 ...
    A=np.array([[p,-p,0],[-p,1,-(1-p)],[0,-(1-p),1]]); return np.linalg.solve(A,-np.ones(3))[0]
for p in [0.05,0.2,0.5,0.59,0.8,0.95]: print(p,round(J(p),2))
r=minimize_scalar(lambda p:-J(p),bounds=(0.01,0.99),method="bounded"); print("optimum p",r.x,J(r.x))
th=0.0;lr=0.002
def ep(p):
    s=0;tr=[];t=0
    while s!=3 and t<1000:
        a=1 if rng.random()<p else 0
        tr.append(a); t+=1
        if s==0: s=1 if a else 0
        elif s==1: s=0 if a else 2
        else: s=3 if a else 1
    return tr
ps=[]
for e in range(4000):
    p=1/(1+math.exp(-th)); tr=ep(p); G=-len(tr)
    g=sum((a-p) for a in tr)*G   # REINFORCE (no baseline)
    th+=lr*g/ (1+0*e); th=max(min(th,6),-6)
    if e%800==0 or e==3999: ps.append(round(p,3))
print("REINFORCE p trace",ps)
print("== S16 CTR auction")
def auc(y,s):
    from scipy.stats import rankdata
    r=rankdata(s); n1=y.sum();n0=len(y)-n1; return (r[y==1].sum()-n1*(n1+1)/2)/(n1*n0)
def sim(nq=40000,m=6):
    grp=rng.random((nq,m))<0.5  # group X ads
    q=np.where(grp,rng.beta(1,35,(nq,m)),rng.beta(1,12,(nq,m)))   # true CTR: X low, Y high
    bid=np.where(grp,rng.uniform(1,3,(nq,m)),rng.uniform(0.3,1.2,(nq,m)))
    lq=np.log(q/(1-q))
    pA=1/(1+np.exp(-(lq+rng.normal(0,0.9,q.shape))))              # noisy, calibrated-ish
    pB=1/(1+np.exp(-(0.8*lq+rng.normal(0,0.4,q.shape)+np.where(grp,0.9,-0.1)))) # sharper but X over-predicted
    y=rng.random(q.shape)<q
    out={}
    for n,p in [("A",pA),("B",pB)]:
        w=np.argmax(p*bid,1); val=(q*bid)[np.arange(nq),w].mean()
        ll=-np.mean(y*np.log(p)+(1-y)*np.log(1-p))
        eceX=abs(p[grp].mean()-q[grp].mean())/q[grp].mean()
        out[n]=(auc(y.ravel().astype(int),p.ravel()),ll,p.mean()/q.mean(),eceX,val)
    return out
o=sim(); 
for k,v in o.items(): print(k,"AUC %.4f logloss %.4f mean p/true %.2f relative err on group X %.2f revenue/query %.4f"%v)
print("== S17 position bias")
nd=300;rel=rng.beta(2,8,nd); K=10; theta=1/np.arange(1,K+1)
logscore=rel+rng.normal(0,0.12,nd)  # old ranker
nsess=60000;imp=np.zeros(nd);clk=np.zeros(nd);ipw_den=np.zeros(nd)
for s in range(nsess):
    cand=rng.choice(nd,30,replace=False); order=cand[np.argsort(-(logscore[cand]+rng.normal(0,0.1,30)))][:K]
    pc=theta*rel[order]; c=rng.random(K)<pc
    imp[order]+=1; clk[order]+=c; ipw_den[order]+=theta
nz=imp>200
naive=clk/np.maximum(imp,1); ipw=clk/np.maximum(ipw_den,1e-9)
print("items with data",nz.sum(),"naive tau",kendalltau(naive[nz],rel[nz])[0],"ipw tau",kendalltau(ipw[nz],rel[nz])[0])
print("naive mean est/true by avg position tercile: see bias")
avgpos=np.zeros(nd)
print("== S18 OPE")
K=8;n=4000
def one():
    x=rng.normal(size=(n,3)); W=rng.normal(size=(3,K)); mu=x@W
    r_prob=1/(1+np.exp(-(mu+0.3*rng.normal(size=(n,K))-1)))
    logit=2.0*mu*0+0.7*rng.normal(size=(n,K))+0.0*mu
    # logging policy: softmax over noisy context-dependent scores (some skew)
    sc=0.6*mu+np.array([0.5,0,0,0,0,0,0,-0.5]); pl=np.exp(sc);pl/=pl.sum(1,keepdims=True)
    a=np.array([rng.choice(K,p=pl[i]) for i in range(n)]);
    rew=(rng.random(n)<r_prob[np.arange(n),a]).astype(float)
    tgt=np.argmax(mu+0.0,1) # greedy w.r.t. true mu (good policy)
    true=r_prob[np.arange(n),tgt].mean()
    w=(a==tgt)/pl[np.arange(n),a]
    ips=(w*rew).mean(); snips=(w*rew).sum()/w.sum()
    # direct method with a misspecified (linear-prob) reward model fit on logged data
    from sklearn.linear_model import LogisticRegression
    Xf=np.c_[x,np.eye(K)[a]]; lr=LogisticRegression(max_iter=300).fit(Xf,rew)
    pred=lr.predict_proba(np.c_[x,np.eye(K)[tgt]])[:,1]; dm=pred.mean()
    pall=np.stack([lr.predict_proba(np.c_[x,np.eye(K)[np.full(n,k)]])[:,1] for k in range(K)],1)
    dr=(pred+ w*(rew-pall[np.arange(n),a])).mean()
    return true,ips,snips,dm,dr
R=np.array([one() for _ in range(30)])
true=R[:,0]
for i,nm in enumerate(["IPS","SNIPS","DM","DR"],1): print(nm,"bias %.4f sd %.4f rmse %.4f"%((R[:,i]-true).mean(),(R[:,i]-true).std(),np.sqrt(((R[:,i]-true)**2).mean())))
print("true value mean",true.mean())
print("== S19 delayed feedback")
n=400000; age=rng.uniform(0,14,n); conv=rng.random(n)<0.05; delay=rng.exponential(3.0,n)
obs=conv&(delay<=age)
print("naive CVR",obs.mean(),"true",conv.mean())
for a0,a1 in [(0,1),(1,3),(3,7),(7,14)]:
    m=(age>=a0)&(age<a1); print("age",a0,a1,"naive",obs[m].mean())
F=1-np.exp(-age/3.0); print("corrected (known delay dist)",obs.sum()/F.sum())
w=age>=10; print("wait-window only age>=10: CVR",obs[w].mean(),"keeps",w.mean())
print("== S20 ETA learning curve")
from sklearn.ensemble import HistGradientBoostingRegressor
def gen(n):
    ox,oy,dx,dy=[rng.uniform(0,20,n) for _ in range(4)]; hr=rng.uniform(0,24,n); wd=rng.integers(0,7,n)
    dist=np.hypot(ox-dx,oy-dy)*1.3
    cong=1+0.8*np.exp(-((ox-10)**2+(oy-10)**2)/40)*(np.exp(-(hr-8.5)**2/2)+np.exp(-(hr-17.5)**2/2))*(wd<5)
    base=dist/0.5*cong+3  # minutes: 30 km/h
    T=base*np.exp(rng.normal(0,0.25,n)-0.25**2/2*0)
    return np.c_[ox,oy,dx,dy,hr,wd],T,base
Xte,Tte,Bte=gen(100000)
mae_floor=np.abs(Tte-Bte*np.exp(0)).mean(); med=Bte; print("oracle (true mean-structure) MAE",np.abs(Tte-Bte).mean(),"mean T",Tte.mean())
for n in [1000,10000,100000,1000000]:
    X,T,_=gen(n); m=HistGradientBoostingRegressor(loss="absolute_error",max_iter=300 if n<1e6 else 300).fit(X,T)
    print(n,"MAE",np.abs(m.predict(Xte)-Tte).mean())
print("== S21 break detection metrics")
fps=24;nfr=45*60*fps; true_idx=np.array([8*60*fps,22*60*fps,36*60*fps])
sc=rng.normal(0,0.3,nfr)
for t in true_idx: sc+=np.exp(-((np.arange(nfr)-(t+rng.integers(-30,30)))**2)/(2*40**2))*1.2
# also spurious scene cuts
for t in rng.integers(0,nfr,25): sc+=np.exp(-((np.arange(nfr)-t)**2)/(2*40**2))*0.9
pred=sc>0.7
y=np.zeros(nfr,bool); y[true_idx]=True
tp=(pred&y).sum(); print("frame-level: positives",y.sum(),"predicted",pred.sum(),"TP",tp,"accuracy",(pred==y).mean())
# NMS peaks with min gap 5 min
order=np.argsort(-sc);chosen=[]
for i in order:
    if sc[i]<0.7: break
    if all(abs(i-c)>5*60*fps for c in chosen): chosen.append(i)
chosen=sorted(chosen); print("chosen (min)",[round(c/fps/60,1) for c in chosen],"true",[round(t/fps/60,1) for t in true_idx])
hit=sum(any(abs(c-t)<=2*fps for c in chosen) for t in true_idx); print("hits within 2s",hit,"of",len(true_idx),"predictions",len(chosen))
print("== S23 selective classification")
n=200000;c=rng.beta(5,1.2,n); pc=np.clip(0.55+0.45*c**3,0,1); ok=rng.random(n)<pc
print("overall accuracy",ok.mean())
from scipy.stats import beta as B
def cp_upper(k,m,al=0.05): return B.ppf(1-al,k+1,m-k) if k<m else 1.0
idx=rng.permutation(n)[:20000]  # audit sample (labels) 
for thr in [0.5,0.7,0.8,0.9,0.95]:
    sel=c>=thr; cov=sel.mean(); err=1-ok[sel].mean()
    s_idx=idx[sel[idx]][:1000]; k=int((~ok[s_idx]).sum()); up=cp_upper(k,len(s_idx))
    cost=cov*(0.1+err*200)+(1-cov)*4
    print("thr",thr,"coverage %.3f error %.4f audit 1000: errors %d upper95 %.4f cost/claim $%.2f"%(cov,err,k,up,cost))
print("cost all auto",0.1+(1-ok.mean())*200,"all human",4)
