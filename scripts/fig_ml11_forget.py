"""Catastrophic forgetting in sequential logistic regression and elastic weight consolidation (diagonal Fisher)."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.special import expit
rng=np.random.default_rng(12); d=20
wA=np.zeros(d); wA[:10]=rng.normal(size=10)*1.5; wB=np.zeros(d); wB[10:]=rng.normal(size=10)*1.5; sc=np.r_[np.ones(10),0.15*np.ones(10)]
def data(w,n,s=1.0): X=rng.normal(size=(n,d))*s; y=(rng.random(n)<expit(X@w)).astype(float); return X,y
XA,yA=data(wA,500,sc); XB,yB=data(wB,500); XAt,yAt=data(wA,5000,sc); XBt,yBt=data(wB,5000)
acc=lambda th,X,y:((X@th>0)==y).mean()
def gd(th,X,y,steps,lr=0.1,lam=0,ts=None,F=None,l2=1e-3,rec=None):
    th=th.copy()
    for s in range(steps):
        g=X.T@(expit(X@th)-y)/len(y)+l2*th
        if lam>0: g+=lam*F*(th-ts)
        th-=lr*g
        if rec is not None: rec.append((acc(th,XAt,yAt),acc(th,XBt,yBt)))
    return th
recA=[]; thA=gd(np.zeros(d),XA,yA,500,rec=recA)
p=expit(XA@thA); F=((p*(1-p))[:,None]*XA**2).mean(0)
rf=[];gd(thA,XB,yB,500,rec=rf); re=[];gd(thA,XB,yB,500,lam=1,ts=thA,F=F,rec=re)
rj=[];gd(np.zeros(d),np.r_[XA,XB],np.r_[yA,yB],500,rec=rj)
print('Fisher on A-features',F[:10].mean(),'on B-features',F[10:].mean())
for nm,r in (('finetune',rf),('EWC lam1',re),('joint',rj)): print(nm,'final accA,accB',np.round(r[-1],3))
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2),sharey=True); t=np.arange(1,501)
for a,(r,ttl) in zip(ax,((rf,'sequential fine-tuning'),(re,'EWC, $\\lambda=1$'))):
    a.plot(np.r_[np.arange(-500,0)+0,t],np.r_[[x[0] for x in recA],[x[0] for x in r]],'k-',label='task A'); a.plot(np.r_[np.arange(-500,0),t],np.r_[[x[1] for x in recA],[x[1] for x in r]],'r--',label='task B')
    a.axvline(0,color='b',ls=':'); a.set_xlabel('gradient step (B starts at 0)'); a.set_ylim(0.45,1.0); a.text(0.03,0.93,ttl,transform=a.transAxes)
ax[0].set_ylabel('test accuracy'); ax[0].legend(loc='center left'); fs.save(fig,'ch34_ml_forget',params=dict(d=d,lam=1))
