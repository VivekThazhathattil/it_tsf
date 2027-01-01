from figstyle import *
rng=np.random.default_rng(1)
K=32; p=0.85**np.arange(K); p/=p.sum(); H=-(p*np.log2(p)).sum(); print('H',H)
Ns=np.unique(np.logspace(1,4,14).astype(int)); R=1500
bp=[];bm=[];sd=[]
for N in Ns:
    c=rng.multinomial(N,p,size=R); q=c/N
    with np.errstate(divide='ignore',invalid='ignore'): h=-np.nansum(np.where(c>0,q*np.log2(q),0),axis=1)
    m=(c>0).sum(1); hm=h+(m-1)/(2*N*np.log(2))
    bp.append((h-H).mean()); bm.append((hm-H).mean()); sd.append(h.std())
Ns=np.array(Ns); bp=np.array(bp); bm=np.array(bm)
print(np.c_[Ns,bp,bm,sd][::3])
fig,ax=plt.subplots(figsize=(4.8,3.2))
ax.loglog(Ns,-bp,'ko-',ms=3,label='plug-in bias (minus sign)')
ax.loglog(Ns,np.abs(bm),'rs--',ms=3,label='Miller--Madow, $|$bias$|$')
ax.loglog(Ns,(K-1)/(2*Ns*np.log(2)),'b-.',label=r'$(K-1)/(2N\ln2)$')
ax.loglog(Ns,np.array(sd),'g:',label='standard deviation')
ax.set_xlabel(r'sample size $N$'); ax.set_ylabel('bits'); ax.legend(fontsize=8)
fig.tight_layout(); save(fig,'ch01_more_plugin',params=dict(K=K,decay=0.85,reps=R,seed=1))
