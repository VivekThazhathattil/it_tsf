import numpy as np, figstyle as fs
from scipy.optimize import brentq
f=np.linspace(1e-4,3,6000)             # Hz (positive frequencies; real signal -> factor 2 in the integral)
st=0.5; f0=0.2; S0=0.02; P=1.0         # dispersion time st (s), noise corner f0 (Hz), noise PSD at f->0 (units^2/Hz), signal variance
Hg=np.exp(-2*np.pi**2*f**2*st**2)      # amplitude response of Gaussian time-smearing; |H|^2 = exp(-4 pi^2 f^2 st^2)
Sn=S0*(1+(f/f0)**2)**(-5/6)            # two-sided noise PSD, -5/3 slope for f>>f0
g=Hg**2/Sn                             # gain-to-noise
nu=brentq(lambda v:2*np.trapezoid(np.clip(v-1/g,0,None),f)-P,1e-6,1e6)
Sx=np.clip(nu-1/g,0,None); C=2*np.trapezoid(0.5*np.log2(1+Sx*g),f)*1  # two-sided density: C=int_{-inf}^{inf} 0.5 log2(1+Sx g) df
Sflat=P/(2*f[-1]); Cflat=2*np.trapezoid(0.5*np.log2(1+Sflat*g),f)
fig,ax=fs.plt.subplots(1,2,figsize=(8.6,3.3))
ax[0].loglog(f,Hg**2,'k-',label=r'$|H|^2$ (dispersion)'); ax[0].loglog(f,Sn/S0,'r--',label=r'noise PSD $/S_0$')
ax[0].set_xlabel('frequency (Hz)'); ax[0].set_ylabel('relative level'); ax[0].set_ylim(1e-8,3); ax[0].legend(fontsize=8)
ax[1].plot(f,Sx,'b-'); ax[1].set_xlim(0,2); ax[1].set_xlabel('frequency (Hz)'); ax[1].set_ylabel('optimal input PSD $S_X(f)$ (units$^2$/Hz)')
fs.save(fig,'ch19_flow',params=dict(sigma_t=st,f0=f0,S0=S0,P=P))
print('C',C,'flat',Cflat,'fmax',f[Sx>0].max(),'nu',nu, 'snr0',P/(2*3)/ (S0))
