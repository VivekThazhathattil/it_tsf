import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
rng=np.random.default_rng(21)
# ---------- 1 transfer entropy (linear Gaussian) pitfalls
def te_lin(src,dst,k=1,cond=None):
    # TE src->dst in bits = 0.5 log2(RSS_restricted/RSS_full), histories length k
    N=len(dst);idx=np.arange(k,N)
    def hist(v): return np.stack([v[idx-j-1] for j in range(k)],1)
    y=dst[idx];Hd=hist(dst);Hs=hist(src);Hc=[hist(c) for c in (cond or [])]
    A=np.hstack([Hd]+Hc);B=np.hstack([A,Hs])
    rss=lambda M:np.sum((y-M@np.linalg.lstsq(M,y,rcond=None)[0])**2)
    return 0.5*np.log2(rss(A)/rss(B))
N=200000
cs=np.linspace(0,0.8,9);t1=[];t2=[]
for c in cs:
    x=np.zeros(N);y=np.zeros(N);e=rng.standard_normal((2,N))
    for t in range(N-1):
        x[t+1]=0.6*x[t]+e[0,t];y[t+1]=0.6*y[t]+c*x[t]+e[1,t]
    t1.append(te_lin(x,y));t2.append(te_lin(y,x))
# common driver
z=np.zeros(N);x=np.zeros(N);y=np.zeros(N);e=rng.standard_normal((3,N))
for t in range(2,N-1):
    z[t+1]=0.9*z[t]+e[0,t];x[t+1]=0.5*x[t]+0.5*z[t]+e[1,t];y[t+1]=0.5*y[t]+0.5*z[t-1]+e[2,t]
cd=dict(xy=te_lin(x,y,2),yx=te_lin(y,x,2),xy_z=te_lin(x,y,2,[z]),yx_z=te_lin(y,x,2,[z]))
print('common driver',cd)
# bias
Ns=np.array([100,300,1000,3000,10000]);fig,ax=plt.subplots(1,3,figsize=(11.6,3.3))
ax[0].plot(cs,t1,'k-o',ms=3,label='$T_{X\\to Y}$');ax[0].plot(cs,t2,'r--s',ms=3,label='$T_{Y\\to X}$')
ax[0].set_xlabel('coupling $c$ ($y_{t+1}=0.6y_t+cx_t+\\xi_t$)');ax[0].set_ylabel('transfer entropy (bit)');ax[0].legend(fontsize=7)
names=['$X\\to Y$','$Y\\to X$','$X\\to Y|Z$','$Y\\to X|Z$'];vals=[cd['xy'],cd['yx'],cd['xy_z'],cd['yx_z']]
ax[1].bar(range(4),vals,color=['k','r','0.6','0.6'],edgecolor='k');ax[1].set_xticks(range(4));ax[1].set_xticklabels(names,fontsize=8);ax[1].set_ylabel('transfer entropy (bit)')
for i,v in enumerate(vals): ax[1].text(i,v+0.002,f'{v:.4f}',ha='center',fontsize=7)
ax[1].set_ylim(0,max(vals)*1.2)
for k,c,l in [(1,'k','-'),(5,'r','--'),(20,'b','-.')]:
    b=[]
    for n in Ns:
        vals_=[]
        for r in range(40 if n<=3000 else 10):
            a=rng.standard_normal(n);bb=rng.standard_normal(n);vals_.append(te_lin(a,bb,k))
        b.append(np.mean(vals_))
    ax[2].loglog(Ns,b,c+l+'o',ms=3,label=f'$k={k}$');ax[2].loglog(Ns,k/(2*Ns*np.log(2)),c+':',lw=0.8)
ax[2].set_xlabel('record length $N$');ax[2].set_ylabel('mean estimated $T$ (bit)');ax[2].legend(fontsize=8)
fig.subplots_adjust(wspace=0.45)
fs.save(fig,'ch23_more_te',params=dict(N=N))
print('te c',np.round(t1,4),np.round(t2,4))
