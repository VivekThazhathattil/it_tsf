import numpy as np, warnings, timeit, time
warnings.filterwarnings('ignore')
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.datasets import make_classification
from sklearn.metrics import roc_auc_score
rng=np.random.default_rng(0)
print('--- membership inference')
X,y=make_classification(1200,20,n_informative=5,flip_y=0.1,random_state=0)
Xin,yin,Xout,yout=X[:300],y[:300],X[300:600],y[300:600]
for nm,m in (('RF deep',RandomForestClassifier(100,random_state=0)),('RF depth3',RandomForestClassifier(100,max_depth=3,random_state=0)),('LogReg',LogisticRegression(max_iter=2000))):
    m.fit(Xin,yin); li=-np.log(np.clip(m.predict_proba(Xin)[np.arange(300),yin],1e-6,1)); lo=-np.log(np.clip(m.predict_proba(Xout)[np.arange(300),yout],1e-6,1))
    print(nm,'train acc %.3f test acc %.3f'%(m.score(Xin,yin),m.score(Xout,yout)),'MIA AUC (loss threshold) %.3f'%roc_auc_score(np.r_[np.ones(300),np.zeros(300)],-np.r_[li,lo]))
print('--- poisoning label flip')
Xa,ya=make_classification(3000,10,n_informative=6,random_state=1); Xt,yt=Xa[2000:],ya[2000:]; Xa,ya=Xa[:2000],ya[:2000]
for frac in (0,.05,.1,.2,.3,.4):
    accs=[]
    for s in range(10):
        r=np.random.default_rng(s); yy=ya.copy(); idx=r.choice(2000,int(frac*2000),replace=False); yy[idx]=1-yy[idx]; accs.append(LogisticRegression(max_iter=1000).fit(Xa,yy).score(Xt,yt))
    print('random flip',frac,'acc %.3f'%np.mean(accs))
# targeted: flip only class 1 samples near boundary? targeted backdoor: add trigger feature
Xp=Xa.copy(); yp=ya.copy(); idx=np.random.default_rng(0).choice(2000,100,replace=False)  # 5% poison, trigger in feature 9 = 8, label -> 0
Xp[idx,9]=8.0; yp[idx]=0
from sklearn.ensemble import GradientBoostingClassifier
m=RandomForestClassifier(100,random_state=0).fit(Xp,yp); Xtr=Xt.copy(); Xtr[:,9]=8.0
c1=Xt[yt==1]; ct=c1.copy(); ct[:,9]=8.0
print('backdoor RF clean acc %.3f'%m.score(Xt,yt),'class1 recall clean %.3f triggered %.3f'%(m.predict(c1).mean(),m.predict(ct).mean()),'clean-trained RF class1 recall triggered',RandomForestClassifier(100,random_state=0).fit(Xa,ya).predict(ct).mean())
print('--- model extraction')
tgt=RandomForestClassifier(100,random_state=0).fit(Xa,ya); 
for q in (50,200,1000,5000):
    Xq=np.random.default_rng(q).standard_normal((q,10))*1.5; yq=tgt.predict(Xq); sur=LogisticRegression(max_iter=2000).fit(Xq,yq); print(q,'queries surrogate agreement with target on test',(sur.predict(Xt)==tgt.predict(Xt)).mean())
print('--- selective prediction')
m=LogisticRegression(max_iter=1000).fit(Xa,ya); p=m.predict_proba(Xt).max(1); pred=m.predict(Xt)
for cov in (1,.9,.7,.5,.3):
    thr=np.quantile(p,1-cov); sel=p>=thr; print('coverage',cov,'selective acc %.3f'%(pred[sel]==yt[sel]).mean())
print('--- M/M/1 and batching')
def mm1(lam,mu,n=200000,seed=0):
    r=np.random.default_rng(seed); a=np.cumsum(r.exponential(1/lam,n)); s=r.exponential(1/mu,n); d=np.zeros(n); t=0
    for i in range(n): t=max(t,a[i])+s[i]; d[i]=t
    return d-a
for rho in (.5,.8,.9,.95):
    mu=100.; lam=rho*mu; w=mm1(lam,mu); print('rho',rho,'mean %.1f ms theory %.1f'%(w.mean()*1e3,1e3/(mu-lam)),'p50 %.1f p99 %.1f theory p99 %.1f'%(np.median(w)*1e3,np.quantile(w,.99)*1e3,-np.log(.01)*1e3/(mu-lam)))
print('--- Young/Daly')
def sim(tau,C,R,M,W=2000.,runs=300,seed=0):
    r=np.random.default_rng(seed); tot=[]
    for _ in range(runs):
        done=0.;t=0.;nxt=r.exponential(M)
        while done<W:
            seg=min(tau,W-done); need=seg+(C if done+seg<W else 0)
            if t+need<=nxt: t+=need; done+=seg
            else: t=nxt+R; nxt=t+r.exponential(M)
        tot.append(t)
    return np.mean(tot)
C=1/60;R=1/60;M=10.   # hours: 1 min checkpoint, restart 1 min, MTBF 10 h
for tau in (.05,.1,.2,.3,.5,1,2,5):
    print('tau h',tau,'mean wall %.1f h'%sim(tau,C,R,M))
print('Young/Daly tau*',np.sqrt(2*C*M))
print('--- pipeline bubble',[(p,m,(p-1)/(m+p-1)) for p,m in ((4,4),(4,16),(4,64),(8,32))])
print('--- memory formulas')
N=110e6; print('BERT-base training Adam fp32 GB',16*N/1e9)
def gpt(L,d,V,ff=4): return L*(4*d*d+2*ff*d*d)+V*d
for nm,(L,d,V) in {'BERT-base-like':(12,768,30522),'7B-like(32,4096,32000)':(32,4096,32000)}.items(): print(nm,'params %.1fM'%(gpt(L,d,V)/1e6))
L,d,H,Hkv,dh=32,4096,32,32,128
for ctx in (2048,8192,32768): print('KV cache GB/seq fp16 ctx',ctx,2*L*Hkv*dh*2*ctx/1e9, 'GQA 8 groups',2*L*8*dh*2*ctx/1e9)
n7=7e9; print('7B weights fp16 GB',n7*2/1e9,'int8',n7/1e9,'int4',n7/2e9,'training Adam mixed 16N GB',16*n7/1e9,'ZeRO-3 on 8 GPUs per-GPU GB',16*n7/8/1e9)
print('--- conv FLOPs')
def conv(k,ci,co,H,W): return k*k*ci*co, k*k*ci*co*H*W
print('3x3 64->64 56x56 params,MACs',conv(3,64,64,56,56))
dw=9*64+64*64; print('dw-sep params',dw,'MACs',dw*56*56,'ratio',dw/(9*64*64), 1/64+1/9)
print('--- roofline CPU')
n=50_000_000; a=rng.standard_normal(n).astype(np.float32); b=rng.standard_normal(n).astype(np.float32)
t=min(timeit.repeat(lambda: np.add(a,b),number=3,repeat=3))/3; print('add',n/t/1e9,'GFLOP/s, GB/s',3*4*n/t/1e9)
t=min(timeit.repeat(lambda: a@b,number=3,repeat=3))/3; print('dot',2*n/t/1e9,'GFLOP/s, GB/s',2*4*n/t/1e9)
M=rng.standard_normal((8000,8000)).astype(np.float32); v=rng.standard_normal(8000).astype(np.float32)
t=min(timeit.repeat(lambda: M@v,number=3,repeat=3))/3; print('matvec',2*8000**2/t/1e9,'GFLOP/s, GB/s',4*8000**2/t/1e9)
M=M[:3000,:3000].copy(); t=min(timeit.repeat(lambda: M@M,number=2,repeat=3))/2; print('matmul',2*3000**3/t/1e9,'GFLOP/s AI',2*3000**3/(3*4*3000**2))
print('AI axpy fp32',2/12,'matvec',2/4,'matmul n=4096',2*4096**3/(3*4*4096**2))
