"""Round-2 figures for chapter 16: weighted sum rate on the MAC pentagon, iterative water-filling, near-far (SIC vs treat-as-noise), cooperation gain, best-user MAC with fading."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
C=lambda x:0.5*np.log2(1+x)
# A: pentagon and weighted sum rate
P1,P2=10.,4.; S=C(P1+P2); a,b=C(P1),C(P2)
fig,ax=plt.subplots(figsize=(4.6,3.8))
pts=[(0,0),(a,0),(a,S-a),(S-b,b),(0,b),(0,0)]
ax.fill(*zip(*pts),color='0.92'); ax.plot(*zip(*pts),'k-')
for mu,c,ls in [((3,1),'r','--'),((1,3),'b','-.')]:
    v=lambda R:mu[0]*R[0]+mu[1]*R[1]
    best=max([(a,S-a),(S-b,b)],key=v); val=v(best)
    x=np.array([0,2.2]); ax.plot(x,(val-mu[0]*x)/mu[1],color=c,ls=ls,lw=1)
    ax.plot(*best,'o',color=c); print(mu,best,val)
ax.plot([0,S],[S,0],'k:',lw=.8)
ax.set_xlim(0,2.2); ax.set_ylim(0,1.9); ax.set_xlabel('$R_1$ (bit per use)'); ax.set_ylabel('$R_2$ (bit per use)')
ax.text(1.2,0.12,'$\\mu=(3,1)$',color='r',fontsize=8); ax.text(0.05,1.45,'$\\mu=(1,3)$',color='b',fontsize=8)
fs.save(fig,'ch16_more2_wsr',params=dict(P1=P1,P2=P2))
# B: iterative water-filling, 2 users, 6 bins
g=np.array([[2.0,1.5,0.4,0.2,1.0,0.1],[0.3,0.2,1.8,2.2,0.9,1.4]]); Pt=np.array([6.,6.]); nb=g.shape[1]
def wf(floor,P):
    lo,hi=0,P+floor.max()
    for _ in range(100):
        m=(lo+hi)/2
        if np.maximum(m-floor,0).sum()>P: hi=m
        else: lo=m
    return np.maximum(lo-floor,0)
p=np.full((2,nb),Pt[:,None]/nb); hist=[]
for it in range(30):
    for k in range(2):
        j=1-k; noise=1+g[j]*p[j]; p[k]=wf(noise/g[k],Pt[k])
    hist.append(0.5*np.log2(1+(g*p).sum(0)).sum())
print('IWF sum rate',hist[0],hist[1],hist[-1],'equal split',0.5*np.log2(1+(g*np.full((2,nb),Pt[:,None]/nb)).sum(0)).sum()); print(np.round(p,3))
fig,axs=plt.subplots(1,2,figsize=(7.2,3.1))
w=0.38; x=np.arange(1,nb+1)
axs[0].bar(x-w/2,p[0],w,color='r',label='user 1'); axs[0].bar(x+w/2,p[1],w,color='b',label='user 2')
axs[0].set_xlabel('frequency bin $f$'); axs[0].set_ylabel('allocated power $P_{k,f}$'); axs[0].set_ylim(0,3.0); axs[0].legend(ncol=2,loc='upper center')
axs[1].plot(range(1,31),hist,'k-o',ms=3); axs[1].set_xlabel('sweep number'); axs[1].set_ylabel('sum rate (bit per use)')
fig.subplots_adjust(wspace=0.35)
fs.save(fig,'ch16_more2_iwf',params=dict(g=g.tolist(),P=Pt.tolist()))
# C: near-far
fig,ax=plt.subplots(figsize=(4.8,3.4))
R=np.linspace(0.01,0.6,400)
for K,c,ls in [(2,'r','-'),(4,'b','--')]:
    Ts=10*np.log10(2**(2*K*R)-1); ax.plot(R,Ts,color=c,ls=ls,label='SIC, $K=%d$'%K)
    s=K*(1-2**(-2*R)); ok=s<1; Tt=np.where(ok,10*np.log10(np.where(ok,s/np.where(ok,1-s,1),1)),np.nan)
    ax.plot(R,Tt,color=c,ls=':',lw=2,label='treat as noise, $K=%d$'%K); print(K,0.5*np.log2(K/(K-1)))
ax.set_ylim(-15,25); ax.set_xlabel('rate per user $R$ (bit per real use)'); ax.set_ylabel('total received power $T/N$ (dB)'); ax.legend(fontsize=7)
fs.save(fig,'ch16_more2_nearfar')
# D: cooperation
snr=np.logspace(-2,2,200); fig,ax=plt.subplots(figsize=(4.8,3.4))
for rho,c,ls in [(0,'k','-'),(0.5,'r','--'),(1,'b','-.')]:
    ax.semilogx(snr,C(2*(1+rho)*snr),color=c,ls=ls,label=r'$\rho=%g$'%rho)
ax.set_xlabel('$P/N$ per user'); ax.set_ylabel('sum rate (bit per use)'); ax.legend()
fs.save(fig,'ch16_more2_coop')
for s in (10,0.1): print(s,C(2*s),C(4*s))
# E: best user vs all-on
rng=np.random.default_rng(1); n=200000; Ks=np.arange(1,17)
def wfrate(gm,Pavg):
    lo,hi=1e-6,1e4
    for _ in range(80):
        m=np.sqrt(lo*hi); pw=np.maximum(m-1/gm,0)
        if pw.mean()>Pavg: hi=m
        else: lo=m
    return C(np.maximum(lo-1/gm,0)*gm).mean()
fig,axs=plt.subplots(1,2,figsize=(7.2,3.2))
for ax,rho in zip(axs,(1.,10.)):
    allon=[];best=[];bestc=[]
    for K in Ks:
        gg=rng.exponential(size=(n,K)); allon.append(C(rho*gg.sum(1)).mean()); gm=gg.max(1)
        best.append(wfrate(gm,K*rho)); bestc.append(C(K*rho*gm).mean())
    ax.plot(Ks,allon,'k-',label='all on'); ax.plot(Ks,bestc,'r--',label='best only, const. power'); ax.plot(Ks,best,'b-.',label='best only, water-filling')
    ax.set_xlabel('number of users $K$'); ax.set_ylabel('sum rate (bit per use)'); ax.text(0.05,0.93,'$\\rho=%g$'%rho,transform=ax.transAxes)
    print(rho,[round(v,2) for v in allon[:4]],[round(v,2) for v in best[:4]],[round(v,2) for v in bestc[:4]],allon[-1],best[-1])
axs[0].legend(fontsize=7,loc='lower right')
fig.subplots_adjust(wspace=0.3)
fs.save(fig,'ch16_more2_bestuser',params=dict(n=n,seed=1))
