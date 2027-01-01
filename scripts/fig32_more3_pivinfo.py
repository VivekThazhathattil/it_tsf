"""ch32 more3: information in a PIV displacement field: per-mode signal-to-noise ratio and rate (Gaussian model)."""
from figstyle import *
n=64;N=n*n;ss=2.0;sn=0.1
kx=np.fft.fftfreq(n,1/n);K=np.sqrt(kx[:,None]**2+kx[None,:]**2);Kf=K.copy();K[0,0]=np.inf
v=K**(-8/3);v[0,0]=0;v*=N*ss**2/v.sum();snr=v/sn**2;R=0.5*np.log2(1+snr);R[0,0]=0
print(R.sum(),N*0.5*np.log2(1+(ss/sn)**2),(snr>1).mean(),R.sum()/N)
kk=np.arange(1,33);Rs=np.array([R[(Kf>=a-0.5)&(Kf<a+0.5)].mean() for a in kk]);Ss=np.array([snr[(Kf>=a-0.5)&(Kf<a+0.5)].mean() for a in kk])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].loglog(kk,Ss,'k-');ax[0].axhline(1,color='r',ls='--');ax[0].set_xlabel('wavenumber $k$ (cycles per field width)');ax[0].set_ylabel('mode signal-to-noise ratio')
ax[1].semilogx(kk,Rs,'b-.');ax[1].axhline(0.5*np.log2(1+(ss/sn)**2),color='k',ls=':',label='independent-vector value');ax[1].set_xlabel('wavenumber $k$ (cycles per field width)');ax[1].set_ylabel('bits per mode (shell average)');ax[1].legend(fontsize=8)
fig.tight_layout();save(fig,'ch32_more3_pivinfo',params=dict(n=n,sig=ss,noise=sn))
