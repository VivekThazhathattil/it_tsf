import numpy as np, figstyle as fs
from scipy.optimize import brentq
f=np.linspace(-.5,.5,4001); H2=1.81+1.8*np.cos(2*np.pi*f); s2=0.1; P=1.
inv=s2/H2
nu=brentq(lambda v:np.trapezoid(np.clip(v-inv,0,None),f)-P,0.01,100); Pf=np.clip(nu-inv,0,None)
Cwf=np.trapezoid(np.log2(1+Pf*H2/s2),f); Cflat=np.trapezoid(np.log2(1+P*H2/s2),f)
Cnaive=np.log2(1+P/s2)  # no-ISI reference
fig,ax=fs.plt.subplots(1,2,figsize=(8.6,3.3))
ax[0].plot(f,H2,'k-',label=r'$|H(f)|^2$'); ax[0].plot(f,inv,'r--',label=r'noise-to-gain $\sigma^2/|H|^2$'); ax[0].axhline(nu,color='b',ls='-.',label='water level $\\nu$')
ax[0].set_ylim(0,2.5); ax[0].set_xlabel('frequency $f$ (cycles/sample)'); ax[0].set_ylabel('gain, level'); ax[0].legend(fontsize=8)
ax[1].plot(f,Pf,'b-'); ax[1].set_xlabel('frequency $f$ (cycles/sample)'); ax[1].set_ylabel(r'optimal input PSD $S_X(f)$')
fs.save(fig,'ch19_isi',params=dict(h=[1,0.9],sigma2=s2,P=P))
print(nu,Cwf,Cflat,Cnaive, f[Pf>0].min(),f[Pf>0].max(), H2.min(),H2.max())
# OFDM, N=16 subcarriers, CP=1
for N in [8,16,64,256]:
    k=np.arange(N); Hk=1.81+1.8*np.cos(2*np.pi*k/N); iv=s2/Hk
    nu=brentq(lambda v:np.sum(np.clip(v-iv,0,None))-N*P,0.01,100); r=np.sum(np.log2(1+np.clip(nu-iv,0,None)*Hk/s2))/(N+1)
    print(N,r)
