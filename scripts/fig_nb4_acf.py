"""nb4: autocorrelation shapes; Wiener-Khinchin check; noisy oscillator (PVC-like) ACF; periodogram identity."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(11);N=2**17
def acf_fft(x,L):
    x=x-x.mean();n=len(x);F=np.fft.rfft(x,2*n);c=np.fft.irfft(np.abs(F)**2)[:L]/n;return c/c[0]
L=400;lag=np.arange(L)
# AR(1)
phi=0.9;e=rng.standard_normal(N);a1=np.empty(N);a1[0]=0
for n in range(N-1):a1[n+1]=phi*a1[n]+e[n+1]
# long memory: spectrum S(f)~f^-0.6 (H=0.8 noise, acf ~ k^(2H-2)=k^-0.4)
f=np.fft.rfftfreq(N);S=np.zeros_like(f);S[1:]=f[1:]**(-0.6);g=np.fft.irfft(np.sqrt(S)*(rng.standard_normal(len(f))+1j*rng.standard_normal(len(f))),N)
# noisy oscillator AR(2): damped period 40 samples
r=0.985;w=2*np.pi/40;b1=2*r*np.cos(w);b2=-r*r;o=np.zeros(N)
for n in range(2,N):o[n]=b1*o[n-1]+b2*o[n-2]+rng.standard_normal()
# periodic with random phase + noise
t=np.arange(N);p=np.cos(2*np.pi*t/40+rng.uniform(0,2*np.pi))+0.5*rng.standard_normal(N)
cs={'periodic + noise':acf_fft(p,L),'AR(1), $\\phi=0.9$':acf_fft(a1,L),'long memory':acf_fft(g,L),'noisy oscillator (AR(2))':acf_fft(o,L)}
for k,v in cs.items():print(k,np.round(v[[1,10,40,80,200,399]],3))
print('AR1 theory lag10',phi**10,'lag40',phi**40,' oscillator theory env lag 40',r**40)
# Wiener-Khinchin identity: periodogram == FFT of biased autocovariance estimator (zero padded)
x=a1[:4096]-a1[:4096].mean();n=len(x);per=np.abs(np.fft.fft(x,2*n))**2/n
c=np.array([np.sum(x[:n-k]*x[k:])/n for k in range(n)]);cc=np.concatenate([c,[0],c[:0:-1]])
print('max |periodogram - FFT(biased acov)| / max =',np.max(np.abs(per-np.fft.fft(cc).real))/per.max())
fig,ax=plt.subplots(1,2,figsize=(7.4,3));sty=['k-','r--','b-.','m:']
for (k,v),s in zip(cs.items(),sty):ax[0].plot(lag,v,s,label=k,lw=1.2)
ax[0].set_xlabel('lag $k$ (samples)');ax[0].set_ylabel('autocorrelation $\\rho(k)$');ax[0].legend(fontsize=7,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=2)
for (k,v),s in zip(list(cs.items())[1:3],['r--','b-.']):ax[1].loglog(lag[1:],np.maximum(v[1:],1e-4),s,label=k)
ax[1].loglog(lag[1:],0.9**lag[1:],'k:',lw=0.8,label='$0.9^k$ (exact)');ax[1].set_ylim(1e-3,1.5)
ax[1].set_xlabel('lag $k$ (samples)');ax[1].set_ylabel('$\\rho(k)$');ax[1].legend(fontsize=7,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=2)
fig.tight_layout();fs.save(fig,'ch32_note_acf',source_data=['simulation fig_nb4_acf.py'],params=dict(N=N,phi=phi))
