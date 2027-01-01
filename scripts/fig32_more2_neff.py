"""ch32 more2: statistical convergence of a sampled Gaussian OU signal: error vs record length and vs sampling rate."""
from figstyle import *
rng=np.random.default_rng(3); TI=1.0   # integral time scale (rho=exp(-t/TI))
def ou(T,fs,nr):
    dt=1/fs; n=int(T*fs); a=np.exp(-dt/TI); x=np.empty((nr,n)); x[:,0]=rng.standard_normal(nr)
    e=np.sqrt(1-a*a)*rng.standard_normal((nr,n))
    for i in range(1,n): x[:,i]=a*x[:,i-1]+e[:,i]
    return x
def est(x):
    m=x.mean(1); v=x.var(1); k=((x-m[:,None])**4).mean(1)/v**2; return m,v,k
nr=1500
Ts=np.array([10,30,100,300]); fs0=4.
R=[]
for T in Ts:
    m,v,k=est(ou(T,fs0,nr)); R.append([m.std(),v.std(),k.std()]); 
R=np.array(R)
fss=np.array([0.5,1,2,4,10,40]); T=100.
Rf=[]
for fs in fss:
    m,v,k=est(ou(T,fs,nr)); Rf.append([m.std(),v.std(),k.std()])
Rf=np.array(Rf)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
for j,(c,mk,l) in enumerate([('k','o','mean'),('r','s','variance'),('b','^','flatness')]):
    ax[0].loglog(Ts/TI,R[:,j],c+mk,label=l); ax[1].semilogx(fss*TI,Rf[:,j],c+mk,label=l)
Tt=np.linspace(10,300,50); ax[0].loglog(Tt,np.sqrt(2*TI/Tt),'k-',lw=0.8,label=r'$\sqrt{2T_I/T}$')
ax[0].set_xlabel(r'record length $T/T_I$');ax[0].set_ylabel('standard error');ax[0].legend(fontsize=7)
ax[1].set_xlabel(r'sampling frequency $f_sT_I$');ax[1].set_ylabel('standard error');ax[1].legend(fontsize=7);ax[1].axhline(np.sqrt(2*TI/T),color='gray',ls=':')
fig.tight_layout();save(fig,'ch32_more2_neff',params=dict(TI=TI,nr=nr))
print('T/TI vs [mean,var,flat] err');print(np.c_[Ts,R,np.sqrt(2*TI/Ts)].round(4));print('fs');print(np.c_[fss,Rf].round(4),np.sqrt(2/T));print('flat pred',np.sqrt(24*2/ (T)))
