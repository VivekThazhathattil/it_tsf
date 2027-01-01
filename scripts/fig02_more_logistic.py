from figstyle import *
rng=np.random.default_rng(5); M=40000; T=300; nmax=14
def run(r):
    x=rng.uniform(0.2,0.8,M)
    for _ in range(200): x=r*x*(1-x)
    b=np.empty((T,M),dtype=np.int64); lam=0.
    for t in range(T):
        b[t]=x>0.5; lam+=np.log2(np.abs(r*(1-2*x))).mean(); x=r*x*(1-x)
    Hn=[0.]
    for n in range(1,nmax+1):
        w=np.zeros((T-n+1,M),dtype=np.int64)
        for k in range(n): w=2*w+b[k:T-n+1+k]
        c=np.bincount(w.ravel(),minlength=2**n)/w.size; c=c[c>0]; Hn.append(-(c*np.log2(c)).sum())
    return np.array(Hn),lam/T
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9)); sty=[('k','-'),('r','--'),('b','-.')]; n=np.arange(1,nmax+1)
for (r,(c,ls)) in zip((4.0,3.9,3.7),sty):
    Hn,lam=run(r); h=np.diff(Hn); print(r,'lambda bits',lam,'H_n',np.round(Hn[[1,2,4,8,12,14]],3),'h_n',np.round(h[[0,1,3,7,11,13]],3))
    ax[0].plot(np.r_[0,n],Hn,c,ls=ls,marker='o',ms=3,label=r'$r=%.1f$'%r)
    ax[1].plot(n,h,c,ls=ls,marker='o',ms=3,label=r'$r=%.1f$'%r); ax[1].axhline(lam,color=c,ls=':',lw=0.9)
ax[0].set_xlabel(r'block length $n$'); ax[0].set_ylabel(r'block entropy $H_n$ [bits]'); ax[0].legend(fontsize=8,loc='upper left')
ax[1].set_xlabel(r'block length $n$'); ax[1].set_ylabel(r'$H_n-H_{n-1}$ [bits]'); ax[1].set_ylim(0,1.1)
fig.tight_layout(); save(fig,'ch02_more_logistic',params=dict(M=M,T=T,nmax=nmax,seed=5))
