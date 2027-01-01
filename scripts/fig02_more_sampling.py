from figstyle import *
rng=np.random.default_rng(3)
D=1/16; T=1.0  # bin width (sigma=1) and correlation time
def formula(dt):
    rho=np.exp(-dt/T); return 0.5*np.log2(2*np.pi*np.e*(1-rho**2))-np.log2(D)
H1=0.5*np.log2(2*np.pi*np.e)-np.log2(D)
def sim(dt,N=1500000):
    rho=np.exp(-dt/T); x=np.empty(N); x[0]=rng.standard_normal(); e=rng.standard_normal(N)*np.sqrt(1-rho**2)
    # AR(1) via scipy lfilter
    from scipy.signal import lfilter
    x=lfilter([1],[1,-rho],e); x=x[1000:]
    q=np.floor(x/D).astype(int); q-=q.min(); K=q.max()+1
    h1=np.bincount(q,minlength=K)/len(q); h1=h1[h1>0]; H=-(h1*np.log2(h1)).sum()
    j=np.bincount(q[:-1]*K+q[1:],minlength=K*K); j=j[j>0]/ (len(q)-1); Hj=-(j*np.log2(j)).sum()
    return Hj-H
dts=np.logspace(-1.7,0.7,200); dsim=np.array([0.05,0.1,0.2,0.5,1,2.0]); hs=np.array([sim(d) for d in dsim])
for d,h in zip(dsim,hs): print(d,h,formula(d))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ok=np.sqrt(1-np.exp(-2*dts/T))>1.0*D
ax[0].semilogx(dts[ok],formula(dts[ok]),'k',label=r'formula'); ax[0].semilogx(dsim,hs,'rs',ms=4,label='simulation')
ax[0].axhline(H1,color='b',ls='--',lw=1,label=r'i.i.d. bound $H(X_n)$'); ax[0].set_xlabel(r'sampling interval $\Delta t/T$'); ax[0].set_ylabel('bits per sample'); ax[0].legend(fontsize=8,loc='lower right'); ax[0].set_ylim(0,7)
ax[1].loglog(dts[ok],formula(dts[ok])/(dts[ok]/T),'k'); ax[1].loglog(dsim,hs/dsim,'rs',ms=4)
ax[1].set_xlabel(r'sampling interval $\Delta t/T$'); ax[1].set_ylabel(r'bits per correlation time $T$')
fig.tight_layout(); save(fig,'ch02_more_sampling',params=dict(binwidth=D,T=T,N=1500000,seed=3))
