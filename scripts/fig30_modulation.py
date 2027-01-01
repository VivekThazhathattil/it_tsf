import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.signal import butter, sosfiltfilt, hilbert
rng=np.random.default_rng(7); fs_=1000.; N=60000; t=np.arange(N)/fs_
def lp(x,f): return sosfiltfilt(butter(4,f,'low',fs=fs_,output='sos'),x)
def bp(x,f1,f2): return sosfiltfilt(butter(4,[f1,f2],'band',fs=fs_,output='sos'),x)
uL=lp(rng.standard_normal(N),1.0); uL/=uL.std()      # large scales ~ 1 Hz
c=bp(rng.standard_normal(N),30,120); c/=c.std()      # small scales 30-120 Hz
res={}
for beta in (0.0,0.02,0.05,0.2,0.4):
    uS=(1+beta*uL)*c
    env=np.abs(hilbert(uS)); E=lp(env,1.0)
    R=np.corrcoef(uL,E)[0,1]; res[beta]=R
print(res)
beta=0.4; uS=(1+beta*uL)*c; E=lp(np.abs(hilbert(uS)),1.0)
fig,ax=plt.subplots(2,1,figsize=(6,4.2),sharex=True)
m=(t>10)&(t<30)
ax[0].plot(t[m],uS[m],'k-',lw=0.4,label=r'$u_S$ (small scales)');ax[0].plot(t[m],E[m]*1.3,'r-',lw=1.2,label=r'filtered envelope $E_L(u_S)$ (scaled)')
ax[0].set_ylabel(r'$u_S/\sigma_S$');ax[0].legend(loc='upper right',ncol=2,fontsize=7);ax[0].set_ylim(-4.5,5.5)
ax[1].plot(t[m],uL[m],'b-',label=r'$u_L$ (large scales, $/\sigma_L$)');ax[1].plot(t[m],(E[m]-E.mean())/E.std(),'r--',label=r'$(E_L-\bar E_L)/\sigma_E$')
ax[1].set_xlabel('time (s)');ax[1].set_ylabel('standardised');ax[1].legend(loc='upper right',ncol=2,fontsize=7);ax[1].set_ylim(-4,5)
fs.save(fig,'ch30_modulation',params=dict(beta=beta,R=res))
