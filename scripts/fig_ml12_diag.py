import numpy as np, figstyle
from figstyle import plt, LS
rng=np.random.default_rng(0)
f=lambda x: np.sin(2*np.pi*x)
def fit(x,y,d): return np.polynomial.polynomial.polyfit(x,y,d)
ev=lambda c,x: np.polynomial.polynomial.polyval(x,c)
xte=rng.uniform(0,1,2000); yte=f(xte)+0.3*rng.standard_normal(2000)
ns=np.unique(np.logspace(np.log10(12),np.log10(400),12).astype(int)); out={}
for d in (1,9):
    tr=[];te=[]
    for n in ns:
        a=[];b=[]
        for r in range(30):
            x=rng.uniform(0,1,n); y=f(x)+0.3*rng.standard_normal(n); c=fit(x,y,d); a.append(np.mean((ev(c,x)-y)**2)); b.append(np.mean((ev(c,xte)-yte)**2))
        tr.append(np.mean(a)); te.append(np.mean(b))
    out[d]=(tr,te)
fig,ax=plt.subplots(1,3,figsize=(11,3.2))
for k,(d,c) in enumerate(((1,'k'),(9,'r'))):
    ax[0].plot(ns,out[d][0],c=c,ls=LS[0],label=f'train, degree {d}'); ax[0].plot(ns,out[d][1],c=c,ls=LS[1],label=f'test, degree {d}')
ax[0].axhline(0.09,c='b',ls=LS[3],label='noise floor $0.3^2$'); ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_ylim(0.05,30); ax[0].set_xlabel('training examples $n$'); ax[0].set_ylabel('mean squared error'); ax[0].legend(fontsize=7)
x=rng.uniform(0,1,200); y=f(x)+0.3*rng.standard_normal(200)
for d,c,ls in ((1,'k',LS[0]),(5,'r',LS[1])):
    co=fit(x,y,d); p=ev(co,x); ax[1].scatter(p,y-p,s=6,c=c,label=f'degree {d}',marker='o' if d==1 else 'x',lw=0.6)
ax[1].axhline(0,c='b',lw=0.8); ax[1].set_xlabel('fitted value'); ax[1].set_ylabel('residual'); ax[1].legend(fontsize=7)
X=np.c_[np.ones(500),rng.standard_normal((500,3))]; yy=X@np.array([1,2,-1,.5])+.1*rng.standard_normal(500); lam=np.linalg.eigvalsh(2*X.T@X/500)[-1]
for lr,c,ls in ((0.01,'k',LS[0]),(0.5/lam*2*0.9,'r',LS[1]),(2.05/lam,'b',LS[2])):
    w=np.zeros(4); h=[]
    for _ in range(60): g=2*X.T@(X@w-yy)/500; w-=lr*g; h.append(np.mean((X@w-yy)**2))
    ax[2].plot(h,c=c,ls=ls,label=f'$\\eta L={lr*lam:.2f}$')
ax[2].set_yscale('log'); ax[2].set_ylim(1e-3,1e8); ax[2].set_xlabel('iteration'); ax[2].set_ylabel('training loss'); ax[2].legend(fontsize=7)
fig.subplots_adjust(wspace=0.38)
for a,l in zip(ax,'abc'): a.text(0.02,0.92,f'({l})',transform=a.transAxes)
print({d:(np.round(out[d][0][-1],3),np.round(out[d][1][-1],3),np.round(out[d][0][0],3),np.round(out[d][1][0],3)) for d in out}, ns[0],ns[-1])
figstyle.save(fig,'ch33_ml_diag',source_data=['simulated: y=sin(2 pi x)+0.3 noise'],params=dict(seed=0,degrees=[1,9],reps=30))
