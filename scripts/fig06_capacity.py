from figstyle import *
from scipy.integrate import quad
def bpsk(snr):
    A=np.sqrt(snr)
    f=lambda y:np.exp(-(y-A)**2/2)/np.sqrt(2*np.pi)*np.log2(2/(1+np.exp(-2*A*y)))
    return quad(f,A-12,A+12)[0]
db=np.linspace(-20,30,251);s=10**(db/10)
fig,ax=plt.subplots(1,2,figsize=(6.8,3.0))
ax[0].plot(db,0.5*np.log2(1+s),'r-',label=r'Gaussian input: $\frac{1}{2}\log_2(1+\mathrm{SNR})$')
ax[0].plot(db,[bpsk(x) for x in s],'k--',label='BPSK input ($\\pm\\sqrt{P}$)')
ax[0].plot(db,s*np.log2(np.e)/2,'b:',label=r'low SNR: $\frac{1}{2}\mathrm{SNR}\log_2 e$');ax[0].plot(db,0.5*np.log2(s),'c-.',label=r'high SNR: $\frac{1}{2}\log_2\mathrm{SNR}$')
ax[0].set_ylim(0,7);ax[0].set_xlim(-20,30);ax[0].set_xlabel(r'$\mathrm{SNR}=P/\sigma^2$ [dB]');ax[0].set_ylabel('bits per real channel use');ax[0].legend(loc='upper left',fontsize=7.5)
from scipy.stats import ncx2
rng=np.random.default_rng(3);snr=1.0;C=0.5*np.log2(1+snr);Rs=np.linspace(0.2,0.8,61);T=4000
for n,c,l in [(20,'k','--'),(100,'b','-.'),(300,'r','-')]:
    Z=rng.standard_normal((T,n));X=np.sqrt(snr)*rng.standard_normal((T,n));Y=X+Z
    q=ncx2.cdf((Z**2).sum(1)/snr,n,(Y**2).sum(1)/snr)
    pe=[np.mean(-np.expm1(np.exp(min(n*R*np.log(2),700))*np.log1p(-np.minimum(q,1-1e-16)))) for R in Rs]
    ax[1].semilogy(Rs,np.maximum(pe,1e-4),color=c,ls=l,label=f'$n={n}$')
ax[1].axvline(C,color='g',ls=(0,(1,1)),label=r'capacity $R=C$')
ax[1].set_xlim(0.2,0.8);ax[1].set_ylim(1e-4,1);ax[1].set_xlabel('rate $R$ [bits per channel use]');ax[1].set_ylabel('error probability $P_e$');ax[1].legend(loc='lower right')
fig.subplots_adjust(wspace=0.32);save(fig,'ch06_capacity',params=dict(seed=3,snr_mc=snr))
