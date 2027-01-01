from figstyle import *
def rate(p,m,R=None):
    b=int(np.ceil(np.log2(m))) if m>1 else 0; c=2**b-m
    rmax=int(40/p)+10 if R is None else R; r=np.arange(rmax); w=p*(1-p)**r
    rem=r%m; bits=r//m+1+np.where(m==1,0,np.where(rem<c,b-1,b))
    return (w*bits).sum()*p     # E[bits per run]/E[run length+1], E[run length+1]=1/p
hb=lambda p:-(p*np.log2(p)+(1-p)*np.log2(1-p))
ps=np.logspace(-3,np.log10(0.4),40); best=[];ms=[]
for p in ps:
    mm=np.unique(np.r_[1:64,np.logspace(0,3.3,60).astype(int)]); rr=[rate(p,m) for m in mm]; i=int(np.argmin(rr)); best.append(rr[i]); ms.append(mm[i])
best=np.array(best)
for p in (0.1,0.01,0.001):
    mm=range(1,2000); rr=[rate(p,m) for m in mm]; i=int(np.argmin(rr)); print(p,'m*',i+1,'rate',rr[i],'h',hb(p),'ratio',rr[i]/hb(p),'1/p',1/p)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].loglog(ps,hb(ps),'k',label=r'$h_b(p)$'); ax[0].loglog(ps,best,'r--',label='best Golomb code'); ax[0].loglog(ps,np.ones_like(ps),'b:',label='raw: 1 bit/sample')
ax[0].set_xlabel(r'burst probability $p$'); ax[0].set_ylabel('bits per sample'); ax[0].legend(fontsize=8,loc='lower right')
ax[1].semilogx(ps,best/hb(ps),'r'); ax[1].axhline(1,color='k',ls=':'); ax[1].set_xlabel(r'burst probability $p$'); ax[1].set_ylabel(r'Golomb rate $/\,h_b(p)$'); ax[1].set_ylim(0.95,1.1)
fig.tight_layout(); save(fig,'ch01_more_golomb')
