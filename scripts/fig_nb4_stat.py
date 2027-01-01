"""nb4: Bernoulli log-likelihood curvature; phase-randomised surrogate test of time-reversal asymmetry."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
th=np.linspace(0.05,0.8,400);th0=0.3
fig,ax=plt.subplots(1,2,figsize=(7.4,3))
for n,s in [(10,'k-'),(40,'r--'),(160,'b-.')]:
    k=th0*n;l=k*np.log(th)+(n-k)*np.log(1-th);ax[0].plot(th,l-l.max(),s,label=f'$n={n}$')
    se=1/np.sqrt(n/(th0*(1-th0)));print(n,'se',se)
ax[0].set_ylim(-8,0.3);ax[0].set_xlabel(r'parameter $\theta$ (success probability)');ax[0].set_ylabel(r'$\ln L(\theta)-\ln L(\hat\theta)$');ax[0].legend(loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=3)
rng=np.random.default_rng(2);N=4096
def asym(x):return np.mean(np.diff(x)**3)/np.std(x)**3
x=np.empty(N);x[0]=0.2
for n in range(N-1):x[n+1]=3.9*x[n]*(1-x[n])
def surr(x):
    F=np.fft.rfft(x);ph=np.exp(1j*rng.uniform(0,2*np.pi,len(F)));ph[0]=1;ph[-1]=1;return np.fft.irfft(np.abs(F)*ph,len(x))
s=np.array([asym(surr(x)) for _ in range(999)]);d=asym(x);print('data',d,'surr mean',s.mean(),'sd',s.std(),'rank p',(np.sum(np.abs(s)>=abs(d))+1)/1000)
ax[1].hist(s,bins=30,color='0.7');ax[1].axvline(d,color='r',ls='--',label='data');ax[1].set_xlabel('time-reversal asymmetry statistic');ax[1].set_ylabel('count (999 surrogates)');ax[1].legend(loc='lower center',bbox_to_anchor=(0.5,1.0))
fig.tight_layout();fs.save(fig,'ch22_note_mle',source_data=['simulation fig_nb4_stat.py'],params=dict(N=N,surrogates=999))
