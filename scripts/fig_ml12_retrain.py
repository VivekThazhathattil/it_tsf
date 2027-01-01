import sys,os,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'ml12'))
import warnings; warnings.filterwarnings('ignore')
import figstyle
from figstyle import plt, LS
from sklearn.linear_model import LogisticRegression
T,B=60,300
def angle(t): return 0.0 if t<20 else (np.pi/2*(t-20)/20 if t<40 else np.pi/2+0.0)   # gradual rotation t=20..40 then stays
def batch(t,r):
    X=r.standard_normal((B,2)); a=angle(t); w=np.array([np.cos(a),np.sin(a)]); y=(X@w+0.3*r.standard_normal(B)>0).astype(int); return X,y
def run(strategy,seed):
    r=np.random.default_rng(seed); H=[batch(t,r) for t in range(T)]; acc=[]; model=None; last=0; S=0; ret=0
    for t in range(T):
        if t==0: model=LogisticRegression().fit(*H[0])
        else:
            X,y=H[t]; acc.append(model.score(X,y))
            if strategy=='fixed': pass
            elif strategy=='all history': Xa=np.vstack([h[0] for h in H[:t+1]]); ya=np.concatenate([h[1] for h in H[:t+1]]); model=LogisticRegression().fit(Xa,ya)
            elif strategy=='window (5 batches)': Xa=np.vstack([h[0] for h in H[max(0,t-4):t+1]]); ya=np.concatenate([h[1] for h in H[max(0,t-4):t+1]]); model=LogisticRegression().fit(Xa,ya)
            elif strategy=='drift-triggered':
                err=1-acc[-1]; S=max(0,S+err-0.05-0.1)   # CUSUM on error rate, reference error 5% plus slack
                if S>0.15: Xa=np.vstack([h[0] for h in H[max(0,t-2):t+1]]); ya=np.concatenate([h[1] for h in H[max(0,t-2):t+1]]); model=LogisticRegression().fit(Xa,ya); S=0; ret+=1
    return np.array(acc),ret
strat=['fixed','all history','window (5 batches)','drift-triggered']; out={}
fig,ax=plt.subplots(figsize=(5.4,3.4))
for s,c,ls in zip(strat,'krbg',LS):
    R=[run(s,k) for k in range(8)]; a=np.mean([x[0] for x in R],0); out[s]=(a.mean(),np.mean([x[1] for x in R]))
    ax.plot(np.arange(1,T),a,c=c,ls=ls,label=s)
ax.axvspan(20,40,color='0.9'); ax.set_xlabel('batch index $t$ (300 labelled examples per batch)'); ax.set_ylabel('accuracy on the next batch'); ax.legend(fontsize=7,loc='lower left')
for s,(m,rt) in out.items(): print(s,'mean acc %.3f retrains %.1f'%(m,rt))
figstyle.save(fig,'ch34_ml_retrain',source_data=['simulated drifting stream'],params=dict(T=T,B=B,out={k:[float(v[0]),float(v[1])] for k,v in out.items()}))
