"""FedAvg on sklearn digits: softmax regression, 10 clients, IID vs 2-class-per-client (non-IID)."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from sklearn.datasets import load_digits
rng=np.random.default_rng(0)
D=load_digits(); X=D.data/16.; y=D.target; idx=rng.permutation(len(y)); te=idx[:497]; tr=idx[497:]
Xtr,ytr,Xte,yte=X[tr],y[tr],X[te],y[te]; K=10; d=64
def sm(Z): Z=Z-Z.max(1,keepdims=True); E=np.exp(Z); return E/E.sum(1,keepdims=True)
def grad(W,Xb,yb): P=sm(Xb@W); P[np.arange(len(yb)),yb]-=1; return Xb.T@P/len(yb)
acc=lambda W:((Xte@W).argmax(1)==yte).mean()
def split(mode,M=10):
    if mode=='iid': return np.array_split(rng.permutation(len(ytr)),M)
    order=np.argsort(ytr,kind='stable'); sh=np.array_split(order,2*M); p=rng.permutation(2*M); return [np.r_[sh[p[2*i]],sh[p[2*i+1]]] for i in range(M)]
def fedavg(parts,E,rounds=60,lr=0.5,bs=32,seed=0):
    r=np.random.default_rng(seed); W=np.zeros((d,K)); hist=[]
    for t in range(rounds):
        loc=[];n=[]
        for p in parts:
            w=W.copy()
            for e in range(E):
                for b in np.array_split(r.permutation(p),max(len(p)//bs,1)): w-=lr*grad(w,Xtr[b],ytr[b])
            loc.append(w);n.append(len(p))
        W=sum(wi*ni for wi,ni in zip(loc,n))/sum(n); hist.append(acc(W))
    return np.array(hist),W
res={}
for mode in ('iid','noniid'):
    parts=split(mode)
    for E in (1,20):
        res[(mode,E)]=fedavg(parts,E)[0]
# centralised reference with the same number of passes: E=1 round == 1 epoch
Wc=np.zeros((d,K)); cen=[]
for t in range(60):
    for b in np.array_split(rng.permutation(len(ytr)),len(ytr)//32): Wc-=0.5*grad(Wc,Xtr[b],ytr[b])
    cen.append(acc(Wc))
for k,v in res.items(): print(k,'round1',v[0].round(3),'round5',v[4].round(3),'round20',v[19].round(3),'round60',v[-1].round(3), 'min over last 10',v[-10:].min().round(3))
print('centralised epoch1',cen[0],'5',cen[4],'20',cen[19],'60',cen[-1])
parts=split('noniid'); print('classes per client',[sorted(set(ytr[p])) for p in parts][:4])
fig,ax=plt.subplots(); r=np.arange(1,61)
ax.plot(r,cen,'k-',label='centralised SGD (epochs)'); ax.plot(r,res[('iid',1)],'r--',label='FedAvg IID, $E=1$'); ax.plot(r,res[("iid",20)],'b-.',label='FedAvg IID, $E=20$')
ax.plot(r,res[('noniid',1)],'c:',label='FedAvg non-IID, $E=1$'); ax.plot(r,res[("noniid",20)],color='m',ls=fs.LS[4],label='FedAvg non-IID, $E=20$')
ax.set_xlabel('communication round (or epoch)'); ax.set_ylabel('test accuracy'); ax.set_ylim(0.3,1.0); ax.legend(loc='lower right')
fs.save(fig,'ch34_ml_fedavg',params=dict(clients=10,rounds=60,lr=0.5,bs=32))
