"""ch03 jq: false-positive rate when a fixed-sample z test is repeated after every batch."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rng=np.random.default_rng(11);n=100;trials=40000
Ks=[1,2,3,5,7,10,15,20,30,50];fix=[];pk=[];ob=[]
for K in Ks:
    x=rng.normal(size=(trials,K,n)).sum(2);z=np.cumsum(x,1)/np.sqrt(n*np.arange(1,K+1))
    fix.append((np.abs(z)>1.96).any(1).mean())
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(Ks,fix,'ko-',ms=3,label='naive $|z|>1.96$ at every look')
ax.axhline(0.05,color='r',ls='--',label='nominal $0.05$')
ax.set_xlabel('number of looks $K$');ax.set_ylabel('false-positive probability');ax.legend(loc='lower right')
fig.tight_layout();print(fs.save(fig,'ch03_jq_peeking',params=dict(batch=n,trials=trials,seed=11),source_data=['Monte Carlo, null hypothesis N(0,1) data']))
