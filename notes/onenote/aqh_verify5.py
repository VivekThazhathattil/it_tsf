# aqh verification part 5: final retuned CTR auction and selective classification (seeds fixed)
import numpy as np
from scipy.stats import rankdata, beta as B
rng=np.random.default_rng(11)
def auc(y,s):
    r=rankdata(s);n1=y.sum();n0=len(y)-n1;return (r[y==1].sum()-n1*(n1+1)/2)/(n1*n0)
sg=lambda z:1/(1+np.exp(-z))
def sim(sigA,sigB,offX,nq=80000,m=6):
    grp=rng.random((nq,m))<0.5
    q=np.where(grp,rng.beta(1,35,(nq,m)),rng.beta(1,12,(nq,m)))
    bid=np.where(grp,rng.uniform(1,3,(nq,m)),rng.uniform(0.3,1.2,(nq,m)))
    lq=np.log(q/(1-q)); y=rng.random(q.shape)<q
    eB=rng.normal(0,sigB,q.shape)
    P={"A":sg(lq+rng.normal(0,sigA,q.shape)),"B":sg(lq+eB+np.where(grp,offX,0)),"B recal":sg(lq+eB)}
    out={}
    for n,p in P.items():
        w=np.argmax(p*bid,1);val=(q*bid)[np.arange(nq),w].mean()
        ll=-np.mean(y*np.log(p)+(1-y)*np.log(1-p))
        out[n]=(auc(y.ravel().astype(int),p.ravel()),ll,p[grp].mean()/q[grp].mean(),p[~grp].mean()/q[~grp].mean(),val)
    return out
for params in [(0.9,0.5,1.5),(0.8,0.5,2.0),(0.7,0.55,2.0)]:
    print(params)
    for k,v in sim(*params).items(): print(" ",k,"AUC %.4f logloss %.4f pred/true X %.2f Y %.2f value/query %.4f"%v)
print("== S23")
n=300000;c=rng.beta(4,1.6,n); ok=rng.random(n)<1-0.45*np.exp(-4*c)
print("overall acc %.4f"%ok.mean())
aud=rng.permutation(n)
for thr in [0.3,0.5,0.7,0.8,0.9]:
    sel=c>=thr;cov=sel.mean();err=1-ok[sel].mean()
    s=aud[sel[aud]][:2000];k=int((~ok[s]).sum());up=B.ppf(0.95,k+1,len(s)-k)
    print("thr",thr,"cov %.3f err %.4f audit errors %d/2000 upper95 %.4f cost $%.2f"%(cov,err,k,up,cov*(0.1+err*200)+(1-cov)*4))
ths=np.linspace(0,0.99,100);cs=[]
for t in ths:
    sel=c>=t;cov=sel.mean();err=1-ok[sel].mean();cs.append(cov*(0.1+err*200)+(1-cov)*4)
i=int(np.argmin(cs));print("best thr %.2f cost %.2f cov %.3f"%(ths[i],cs[i],(c>=ths[i]).mean()),"all auto %.2f"%(0.1+(1-ok.mean())*200))
print("== S16 final sweep")
for params in [(1.0,0.3,0.5),(1.0,0.3,0.8),(1.0,0.3,1.1),(1.0,0.3,1.4)]:
    print(params)
    for k,v in sim(*params).items(): print(" ",k,"AUC %.4f logloss %.4f pred/true X %.2f Y %.2f value/query %.4f"%v)
