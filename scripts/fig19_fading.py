import numpy as np, figstyle as fs
from scipy.special import exp1
from scipy.optimize import brentq
snr_dB=np.linspace(-10,30,200); snr=10**(snr_dB/10)
erg=np.exp(1/snr)*exp1(1/snr)/np.log(2); awgn=np.log2(1+snr)
fig,ax=plt=fs.plt.subplots(1,2,figsize=(8.6,3.3))
ax[0].plot(snr_dB,awgn,'k-',label='AWGN, no fading'); ax[0].plot(snr_dB,erg,'r--',label='Rayleigh, ergodic (CSIR)')
ax[0].set_xlabel('average SNR (dB)'); ax[0].set_ylabel('rate (bit/channel use)'); ax[0].legend()
for eps,c,ls in [(0.1,'b','-'),(0.01,'c','--'),(0.001,'m','-.')]:
    ax[1].plot(snr_dB,np.log2(1-snr*np.log(1-eps)),color=c,ls=ls,label=r'$\epsilon=%g$'%eps)
ax[1].plot(snr_dB,erg,'r:',label='ergodic'); ax[1].plot(snr_dB,awgn,'k-',lw=0.8,label='AWGN')
ax[1].set_xlabel('average SNR (dB)'); ax[1].set_ylabel('rate (bit/channel use)'); ax[1].legend(); ax[1].set_ylim(0,10)
fs.save(fig,'ch19_fading',params=dict(note='Rayleigh |h|^2~Exp(1), outage rate log2(1-snr*ln(1-eps))'))
# CSIT vs CSIR
def wf(s):
    g=np.linspace(1e-6,60,400001); pg=np.exp(-g)
    def pw(lam): return np.trapezoid(np.clip(1/lam-1/(s*g),0,None)*pg,g)
    lam=brentq(lambda l:pw(l)-1,1e-9,1e3)
    return np.trapezoid(np.log2(np.clip(s*g/lam,1,None))*pg,g)
sn=10**(np.linspace(-5,25,25)/10)
cw=np.array([wf(s) for s in sn])
fig,ax=fs.plt.subplots(figsize=(5.2,3.3))
ax.plot(np.log10(sn)*10,np.log2(1+sn),'k-',label='AWGN')
ax.plot(np.log10(sn)*10,np.exp(1/sn)*exp1(1/sn)/np.log(2),'r--',label='CSIR only (constant power)')
ax.plot(np.log10(sn)*10,cw,'b-.',label='CSIT+CSIR (water-filling in time)')
ax.set_xlabel('average SNR (dB)'); ax.set_ylabel('rate (bit/channel use)'); ax.legend()
fs.save(fig,'ch19_csit',params=dict(note='Rayleigh, numerical water-filling over fading state'))
print(cw[[0,12,24]], sn[[0,12,24]])
