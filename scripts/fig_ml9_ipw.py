"""ml9: IPW estimates of an ATE of 2 under good and poor overlap (logistic propensity of slope k)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from sklearn.linear_model import LogisticRegression
rng=np.random.default_rng(1); fig,ax=plt.subplots(1,2,figsize=(7.4,2.9)); res={}
for k in [1.5,8]:
    r=[]
    for rep in range(400):
        S=rng.standard_normal(2000); e=1/(1+np.exp(-k*S)); T=rng.random(2000)<e; Y=5-2*S+2*T+rng.standard_normal(2000)
        eh=np.clip(LogisticRegression(C=1e6,max_iter=1000).fit(S[:,None],T).predict_proba(S[:,None])[:,1],1e-9,1-1e-9); r.append(np.mean(T*Y/eh-(1-T)*Y/(1-eh)))
    res[k]=np.array(r)
S=np.linspace(-3,3,200)
for k,c,ls in [(1.5,'b','-'),(8,'r','--')]: ax[0].plot(S,1/(1+np.exp(-k*S)),color=c,ls=ls,label=f'slope $k={k}$')
ax[0].set_xlabel('covariate $s$'); ax[0].set_ylabel('propensity $e(s)$'); ax[0].legend()
b=np.linspace(-15,15,61)
for k,c in [(1.5,'b'),(8,'r')]: ax[1].hist(np.clip(res[k],-15,15),bins=b,histtype='step',color=c,label=f'$k={k}$, sd $={res[k].std():.2f}$')
ax[1].axvline(2,color='k',ls=':',label='true ATE $=2$'); ax[1].set_xlabel('IPW estimate of the ATE'); ax[1].set_ylabel('count (400 repeats)'); ax[1].legend()
fig.tight_layout(); fs.save(fig,'ch33_ml_ipw',params=dict(n=2000,reps=400))
print({k:(v.mean(),v.std(),np.median(v)) for k,v in res.items()})
