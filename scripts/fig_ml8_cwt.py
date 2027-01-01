import numpy as np, math, matplotlib.pyplot as plt, figstyle as fs
t=np.arange(1024); chirp=np.sin(2*np.pi*(0.02*t+0.08*t**2/2048)); burst=np.zeros(1024); burst[600:640]=np.sin(2*np.pi*.35*t[600:640])*np.hanning(40); x=chirp+2*burst
def cwt(x,scales,w0=6.):
    out=np.zeros((len(scales),len(x)),complex)
    for i,s in enumerate(scales):
        M=int(min(5*s,(len(x)-1)//2)); tt=np.arange(-M,M+1)/s; psi=np.pi**-.25*np.exp(1j*w0*tt)*np.exp(-tt**2/2)/s
        out[i]=np.convolve(x,np.conj(psi)[::-1],mode='same')
    return out
freqs=np.geomspace(.01,.45,100); A=np.abs(cwt(x,6./(2*np.pi*freqs)))
P=np.abs(np.fft.rfft(x))**2/len(x); f=np.fft.rfftfreq(len(x))
fig,ax=plt.subplots(1,3,figsize=(7.2,2.9),gridspec_kw=dict(width_ratios=[1.0,1.5,.9]))
ax[0].plot(t,x,'k',lw=.7); ax[0].set_xlabel('$t$'); ax[0].set_ylabel('$x(t)$')
im=ax[1].pcolormesh(t,freqs,A,cmap='gray_r',shading='auto',rasterized=True); ax[1].set_yscale('log'); ax[1].set_xlabel('$t$'); ax[1].set_ylabel('frequency $f$ (cycles per sample)')
ax[1].plot(t,.02+.08*t/1024,'r--',lw=.9); ax[1].annotate('burst',(620,.35),(300,.33),arrowprops=dict(arrowstyle='->',color='b'),color='b')
ax[2].semilogy(P,f,'k',lw=.7); ax[2].set_ylim(.01,.45); ax[2].set_xlabel('periodogram'); ax[2].set_ylabel('$f$')
fig.tight_layout(); fs.save(fig,'ch33_ml_cwt',params=dict(w0=6,freqs='geomspace(.01,.45,100)',norm='1/s'))
