import sys,os,time,timeit,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'ml12'))
import warnings; warnings.filterwarnings('ignore')
import figstyle
from figstyle import plt, LS
rng=np.random.default_rng(0)
def best(f,rep=5): return min(timeit.repeat(f,number=1,repeat=rep))
from scratch import kmeans
res={}
ns=[250,500,1000,2000,4000]
res['matmul $n\\times n$']=(ns,[best(lambda A=rng.standard_normal((n,n)):A@A,3) for n in ns])
nl=[10**4,10**5,10**6,4*10**6]
res['sort $n$ numbers']=(nl,[best(lambda x=rng.standard_normal(n):np.sort(x)) for n in nl])
nk=[1000,2000,4000,8000,16000]
def kmstep(X,C): d=(X**2).sum(1)[:,None]-2*X@C.T+(C**2).sum(1)[None]; return d.argmin(1)
res['k-means assignment, $k=20$']=(nk,[best(lambda X=rng.standard_normal((n,10)),C=rng.standard_normal((20,10)):kmstep(X,C)) for n in nk])
npw=[250,500,1000,2000,4000]
def pair(X): s=(X**2).sum(1); return s[:,None]+s[None]-2*X@X.T
res['all pairwise distances']=(npw,[best(lambda X=rng.standard_normal((n,10)):pair(X)) for n in npw])
fig,ax=plt.subplots(figsize=(5.2,3.5)); out={}
for (k,(n,t)),c,ls in zip(res.items(),'krbc',LS):
    n=np.array(n,float); t=np.array(t); m=n>=n[1]; s=np.polyfit(np.log(n[m]),np.log(t[m]),1)[0]; out[k]=round(float(s),2)
    ax.loglog(n,t,c=c,ls=ls,marker='o',ms=4,label=f'{k}: slope {s:.2f}')
ax.set_xlabel('problem size $n$'); ax.set_ylabel('best run time (s)'); ax.legend(fontsize=7)
print(out)
figstyle.save(fig,'ch33_ml_scaling',source_data=['measured on this machine'],params=dict(slopes=out))
