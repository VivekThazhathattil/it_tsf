import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold
rng=np.random.default_rng(5); y2=np.cumsum(rng.normal(size=1000)+.05); L=10
X=np.column_stack([y2[L-i:len(y2)-i] for i in range(1,L+1)]); Y=y2[L:]
n=len(Y); ntr=int(.7*n)
m=RandomForestRegressor(60,min_samples_leaf=2,random_state=0).fit(X[:ntr],Y[:ntr]); p=m.predict(X[ntr:])
oof=np.zeros(n)
for tr,te in KFold(5,shuffle=True,random_state=0).split(X): oof[te]=RandomForestRegressor(60,min_samples_leaf=2,random_state=0).fit(X[tr],Y[tr]).predict(X[te])
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9),sharey=True); tt=np.arange(n)
ax[0].plot(tt,Y,'k',lw=.8,label='data'); ax[0].plot(tt,oof,'r',lw=.5,label='random 5-fold prediction'); ax[0].set_title('')
ax[1].plot(tt,Y,'k',lw=.8,label='data'); ax[1].plot(tt[ntr:],p,'r',lw=1.2,label='forest, trained on $t<%d$'%ntr); ax[1].axvline(ntr,color='b',ls='--')
ax[1].plot(tt[ntr:],X[ntr:,0],'b:',lw=.9,label='persistence')
for a in ax: a.set_xlabel('$t$'); a.legend(loc='upper left')
ax[0].set_ylabel('$y_t$'); fig.tight_layout(); fs.save(fig,'ch33_ml_walkfwd',params=dict(seed=5,L=L,drift=.05))
