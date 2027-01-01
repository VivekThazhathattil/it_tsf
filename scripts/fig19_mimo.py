import numpy as np, figstyle as fs
rng=np.random.default_rng(1)
def cap(nt,nr,snr,N=4000):
    H=(rng.standard_normal((N,nr,nt))+1j*rng.standard_normal((N,nr,nt)))/np.sqrt(2)
    G=H@H.conj().transpose(0,2,1)
    M=np.eye(nr)+snr/nt*G
    return np.linalg.slogdet(M)[1].mean()/np.log(2)
dB=np.arange(-5,31,5); fig,ax=fs.plt.subplots(1,2,figsize=(8.6,3.3))
res={}
for (nt,nr),c,ls in [((1,1),'k','-'),((2,2),'r','--'),((4,4),'b','-.'),((1,4),'c',':')]:
    y=[cap(nt,nr,10**(d/10)) for d in dB]; res[(nt,nr)]=y
    ax[0].plot(dB,y,color=c,ls=ls,marker='o',ms=3,label=r'$n_t=%d,\ n_r=%d$'%(nt,nr))
ax[0].set_xlabel('SNR (dB)'); ax[0].set_ylabel('ergodic capacity (bit/s/Hz)'); ax[0].legend()
ns=np.arange(1,17); y=[cap(n,n,10.0,2000) for n in ns]
ax[1].plot(ns,y,'r-o',ms=3,label='Monte Carlo, 10 dB'); ax[1].plot(ns,ns*np.log2(1+10.0/1)*0+ns*(y[-1]/ns[-1]),'k--',lw=0.8,label='straight line through last point')
ax[1].set_xlabel(r'$n_t=n_r=n$'); ax[1].set_ylabel('ergodic capacity (bit/s/Hz)'); ax[1].legend()
fs.save(fig,'ch19_mimo',params=dict(trials=4000,model='iid Rayleigh, equal power over transmit antennas'))
for k,v in res.items(): print(k,np.round(v,2))
print(np.round(y,2))
