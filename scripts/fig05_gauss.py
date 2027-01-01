from figstyle import *
from scipy.stats import gamma, norm
from scipy.integrate import trapezoid as trz
tk=lambda ax,x,y,fx='{:.1f}',fy='{:.1f}':(ax.set_xticks(x),ax.set_xticklabels([fx.format(t) for t in x]),ax.set_yticks(y),ax.set_yticklabels([fy.format(t) for t in y]))
# (1) maximum entropy
x=np.linspace(-14,14,28001); b=1/np.sqrt(2); a=np.sqrt(3)
pdfs={'Gaussian':norm.pdf(x),'Laplace':np.exp(-abs(x)/b)/(2*b),'uniform':np.where(abs(x)<=a,1/(2*a),0)}
fig,ax=plt.subplots(figsize=(5.2,3.3)); hh={}
for (k,f),ls,c in zip(pdfs.items(),['-','--','-.'],'rbk'):
    m=f>0; hh[k]=-trz(f[m]*np.log2(f[m]),x[m]); ax.plot(x,f,color=c,ls=ls,label=f'{k}: $h={hh[k]:.3f}$ bits')
ax.set(xlabel=r'$x/\sigma$',ylabel=r'$f(x)$',xlim=(-4,4),ylim=(0,.8)); ax.legend(loc='upper right'); tk(ax,np.arange(-4,5,2),np.linspace(0,.8,5),'{:.1f}')
save(fig,'ch05_maxent',params=dict(sigma=1,h=hh)); print(hh,.5*np.log2(2*np.pi*np.e))
# (2) PAM constellation capacity
def pam_I(M,snr_db):
    s=10**(snr_db/10); d=np.sqrt(12*s/(M*M-1)); xs=d*(np.arange(M)-(M-1)/2)
    y=np.linspace(xs[0]-9,xs[-1]+9,6001); f=norm.pdf(y[:,None]-xs[None,:]).mean(1); m=f>1e-300
    return -trz(f[m]*np.log2(f[m]),y[m])-.5*np.log2(2*np.pi*np.e)
sn=np.linspace(-5,30,141); fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.plot(sn,.5*np.log2(1+10**(sn/10)),'r-',lw=1.8,label=r'Gaussian input: $\frac{1}{2}\log_2(1+\mathrm{SNR})$')
for M,ls,c in zip([2,4,8,16],['--','-.',':',(0,(5,1,1,1,1,1))],'bcmg'):
    ax.plot(sn,[pam_I(M,s) for s in sn],color=c,ls=ls,label=f'{M}-PAM, uniform')
ax.set(xlabel=r'SNR $=P/\sigma^2$ [dB]',ylabel=r'$I(X;Y)$ [bits/real use]',xlim=(-5,30),ylim=(0,5)); ax.legend(loc='upper left',fontsize=8); tk(ax,np.arange(-5,31,5),np.arange(0,6),'{:.1f}','{:.1f}')
save(fig,'ch05_pam_capacity',params=dict(M=[2,4,8,16]))
g=.5*np.log2(np.pi*np.e/6); print('shaping gap bits',g,'dB',10*np.log10(np.pi*np.e/6))
# (3) peak constraint: Blahut-Arimoto
def ba(A,K=161,it=400):
    xs=np.linspace(-A,A,K); y=np.linspace(-A-7,A+7,max(1200,int(4*(2*A+14)/.1)//1)); dy=y[1]-y[0]
    W=norm.pdf(y[:,None]-xs[None,:])*dy; W/=W.sum(0); p=np.ones(K)/K
    for _ in range(it):
        q=W@p; D=(W*np.log(np.where(W>0,W,1)/np.where(q>0,q,1)[:,None])).sum(0); p=p*np.exp(D); p/=p.sum()
    q=W@p; return (p*(W*np.log2(np.where(W>0,W,1)/np.where(q>0,q,1)[:,None])).sum(0)).sum(), xs[p>1e-3]
As=np.array([.25,.5,1,1.5,2,3,4,6,8,12,16]); Cp=[ba(A,K=int(max(81,min(321,A*12))))[0] for A in As]
Af=np.logspace(-1,1.3,200); fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.loglog(Af,.5*np.log2(1+Af**2),'r-',label=r'average power $P=A^2$: $\frac{1}{2}\log_2(1+A^2/\sigma^2)$')
ax.loglog(Af,.5*np.log2(1+Af**2/3),'b--',label=r'average power $P=A^2/3$')
ax.loglog(As,Cp,'ko',ms=4,label=r'peak limit $|X|\leq A$ (Blahut--Arimoto)')
Ah=np.logspace(.3,1.3,50); ax.loglog(Ah,np.log2(1+2*Ah/np.sqrt(2*np.pi*np.e)),'k:',label=r'uniform-input estimate $\log_2(1+\frac{2A}{\sqrt{2\pi e}\,\sigma})$')
ax.set(xlabel=r'$A/\sigma$',ylabel=r'$C$ [bits/use]',xlim=(.1,20),ylim=(.01,10)); ax.legend(loc='upper left',fontsize=7.5); ax.set_xticks([.1,1,10,20]); ax.set_xticklabels(['0.1','1.0','10.0','20.0']); ax.set_yticks([.01,.1,1,10]); ax.set_yticklabels(['0.01','0.10','1.00','10.00']); ax.minorticks_off()
save(fig,'ch05_peak_vs_power',params=dict(A=As.tolist(),C=[float(c) for c in Cp])); print(list(zip(As,np.round(Cp,3))))
# (4) concentration
fig,(a1,a2)=plt.subplots(1,2,figsize=(6.6,2.9)); xx=np.linspace(0,3,1500)
for n,ls,c in zip([1,4,16,64,256],['-','--','-.',':',(0,(5,1,1,1,1,1))],'kbrmg'):
    a1.plot(xx,gamma.pdf(xx,n/2,scale=2/n),color=c,ls=ls,label=f'$n={n}$')
a1.set(xlabel=r'$\frac{1}{n\sigma^2}\sum_{i=1}^{n}Z_i^2$',ylabel='pdf',xlim=(0,3),ylim=(0,6)); a1.legend(fontsize=7.5); tk(a1,np.arange(4)*1.0,np.arange(0,7,2)*1.0)
n=np.arange(1,401)
for e,ls,c in zip([.01,.05,.1],['-','--','-.'],'rbk'): a2.plot(n,1-(1-e)**n,color=c,ls=ls,label=f'$\\epsilon={e}$')
a2.set(xlabel=r'dimension $n$',ylabel='shell volume fraction',xlim=(0,400),ylim=(0,1)); a2.legend(loc='lower right'); tk(a2,np.arange(0,401,100)*1.0,np.linspace(0,1,6),'{:.0f}')
fig.tight_layout(); save(fig,'ch05_concentration',params=dict(n=[1,4,16,64,256]))
# (5) Shannon-Hartley vs W and fading
fig,(a1,a2)=plt.subplots(1,2,figsize=(6.6,2.9)); w=np.logspace(-2,2,300)
a1.semilogx(w,w*np.log2(1+1/w),'r-',label=r'$W\log_2(1+P/N_0W)$'); a1.axhline(1/np.log(2),color='k',ls=':'); a1.text(.012,1.2,r'$\frac{P}{N_0}\log_2 e=1.443\,P/N_0$',fontsize=8)
a1.set(xlabel=r'$W N_0/P$',ylabel=r'$C N_0/P$ [bits per unit $P/N_0$]',xlim=(.01,100),ylim=(0,1.6)); a1.set_xticks([.01,.1,1,10,100]); a1.set_xticklabels(['0.01','0.1','1.0','10.0','100.0']); a1.set_yticks(np.linspace(0,1.6,5)); a1.set_yticklabels([f'{t:.1f}' for t in np.linspace(0,1.6,5)]); a1.minorticks_off(); a1.legend(loc='lower right',fontsize=8)
hh_=np.linspace(-8,8,4001); db=np.arange(0,31,1.)
cf=[trz(norm.pdf(hh_)*.5*np.log2(1+10**(s/10)*hh_**2),hh_) for s in db]
a2.plot(db,.5*np.log2(1+10**(db/10)),'r-',label=r'AWGN: $\frac{1}{2}\log_2(1+\mathrm{SNR})$'); a2.plot(db,cf,'b--',label=r'fading, CSIR: $\frac{1}{2}\mathbb{E}\log_2(1+h^2\mathrm{SNR})$')
a2.set(xlabel='average SNR [dB]',ylabel=r'$C$ [bits/real use]',xlim=(0,30),ylim=(0,5)); a2.legend(loc='upper left',fontsize=7.5); tk(a2,np.arange(0,31,10)*1.,np.arange(0,6)*1.,'{:.1f}','{:.1f}')
fig.tight_layout(); save(fig,'ch05_bandwidth_fading',params=dict(h='N(0,1) real Gaussian fading'))
print('fading 10 dB',cf[10],.5*np.log2(11),'20dB',cf[20],.5*np.log2(101))
