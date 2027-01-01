# aqh verification part 4: retuned simulations (REINFORCE corridor, CTR auction, selective classification)
import numpy as np, math
from scipy.stats import rankdata, beta as B
rng=np.random.default_rng(5)
print("== S15 REINFORCE on aliased corridor (running baseline)")
def ep(p,cap=400):
    s=0;tr=[]
    while s!=3 and len(tr)<cap:
        a=1 if rng.random()<p else 0; tr.append(a)
        if s==0: s=1 if a else 0
        elif s==1: s=0 if a else 2
        else: s=3 if a else 1
    return tr
for start in [-3.0,3.0]:
    th=start;b=-20.0;trace=[]
    for e in range(20000):
        p=1/(1+math.exp(-th)); tr=ep(p); G=-len(tr)
        th+=0.0008*sum(a-p for a in tr)*(G-b); b+=0.01*(G-b)
        th=min(max(th,-6),6)
        if e%4000==0 or e==19999: trace.append(round(p,3))
    print("start logit",start,"p trace",trace)
# greedy deterministic policies
for p in [0.0,1.0]: print("deterministic p",p,"steps until goal capped at 400:",len(ep(p)))
print("== S16 CTR auction retuned")
def auc(y,s):
    r=rankdata(s);n1=y.sum();n0=len(y)-n1;return (r[y==1].sum()-n1*(n1+1)/2)/(n1*n0)
def sim(a,sigA,sigB,offX,nq=60000,m=6):
    grp=rng.random((nq,m))<0.5
    q=np.where(grp,rng.beta(1,35,(nq,m)),rng.beta(1,12,(nq,m)))
    bid=np.where(grp,rng.uniform(1,3,(nq,m)),rng.uniform(0.3,1.2,(nq,m)))
    lq=np.log(q/(1-q)); y=rng.random(q.shape)<q
    sg=lambda z:1/(1+np.exp(-z))
    pA=sg(lq+rng.normal(0,sigA,q.shape)); pB=sg(lq+rng.normal(0,sigB,q.shape)+np.where(grp,offX,0))
    res={}
    for n,p in [("A",pA),("B",pB)]:
        w=np.argmax(p*bid,1);val=(q*bid)[np.arange(nq),w].mean()
        ll=-np.mean(y*np.log(p)+(1-y)*np.log(1-p))
        res[n]=(auc(y.ravel().astype(int),p.ravel()),ll,p[grp].mean()/q[grp].mean(),p[~grp].mean()/q[~grp].mean(),val)
    return res
r=sim(0,1.0,0.3,0.9)
for k,v in r.items(): print(k,"AUC %.4f logloss %.4f pred/true X %.2f pred/true Y %.2f value/query %.4f"%v)
print("== S23 selective classification retuned")
n=300000;c=rng.beta(6,1.5,n); err_p=0.4*np.exp(-5*c); ok=rng.random(n)<1-err_p
print("overall accuracy %.4f"%ok.mean())
def cpu(k,m,al=0.05): return B.ppf(1-al,k+1,m-k)
aud=rng.permutation(n)
for thr in [0.3,0.5,0.7,0.8,0.9]:
    sel=c>=thr;cov=sel.mean();err=1-ok[sel].mean()
    s=aud[sel[aud]][:2000];k=int((~ok[s]).sum());up=cpu(k,len(s))
    cost=cov*(0.1+err*200)+(1-cov)*4
    print("thr",thr,"coverage %.3f error %.4f audit n=2000 errors %d upper95 %.4f cost/claim $%.2f"%(cov,err,k,up,cost))
print("all-auto cost %.2f"%(0.1+(1-ok.mean())*200),"all human 4.00")
# threshold search for min cost
ths=np.linspace(0,0.99,100);cs=[]
for t in ths:
    sel=c>=t;cov=sel.mean();err=1-ok[sel].mean() if sel.any() else 0;cs.append(cov*(0.1+err*200)+(1-cov)*4)
i=int(np.argmin(cs));print("best thr %.2f cost %.2f coverage %.3f"%(ths[i],cs[i],(c>=ths[i]).mean()))
print("break-even error rate: auto beats human when 0.1+200e<4 -> e<",(4-0.1)/200)
