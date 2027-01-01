"""Best-of-n against a proxy reward with a rare exploit (Goodhart): true reward peaks then falls."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(5); M=40000; ns=[1,2,4,8,16,32,64,128,256,512]; T=[];Pr=[];Fx=[]
for n in ns:
    t=rng.normal(size=(M,n)); ex=rng.random((M,n))<0.01; proxy=t+0.5*rng.normal(size=(M,n))+ex*3.0; true=t-ex*3.0
    k=proxy.argmax(1); r=np.arange(M); T.append(true[r,k].mean()); Pr.append(proxy[r,k].mean()); Fx.append(ex[r,k].mean())
kl=[np.log(n)-(n-1)/n for n in ns]
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2)); ax[0].plot(kl,Pr,'r--o',ms=3,label='proxy reward'); ax[0].plot(kl,T,'k-o',ms=3,label='true reward')
ax[0].set_xlabel('KL from base policy (nats)'); ax[0].set_ylabel('mean reward of selection'); ax[0].legend()
ax[1].semilogx(ns,Fx,'b-.o',ms=3); ax[1].set_xlabel('number of candidates $n$'); ax[1].set_ylabel('exploit fraction of selection')
fs.save(fig,'ch33_ml_rewardhack',params=dict(M=M,exploit_prob=0.01,proxy_bonus=3,true_penalty=3))
print(np.round(T,2),np.round(Fx,3))
