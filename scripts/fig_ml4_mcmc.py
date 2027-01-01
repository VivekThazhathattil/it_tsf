import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, numpy as np, matplotlib.pyplot as plt
rng=np.random.default_rng(0)
def acf(x):
    x=x-x.mean();v=np.fft.rfft(x,2*len(x));a=np.fft.irfft(v*np.conj(v))[:len(x)];return a/a[0]
def ess(x):
    a=acf(x);s=0
    for t in range(1,len(a)-1):
        if a[t]+a[t+1]<0: break
        s+=a[t]
    return len(x)/(1+2*s)
fig,axs=plt.subplots(1,2,figsize=(7.2,2.9))
ax=axs[0]
for d,c,ls in zip([1,10,50],'krb',['-','--','-.']):
    scs=[0.3,0.6,1,1.5,2,2.4,3,4,6];acc=[];es=[]
    for sc in scs:
        st=sc/np.sqrt(d);x=rng.normal(size=d);l=-0.5*x@x;n=20000;out=np.empty(n);a=0
        for i in range(n):
            y=x+st*rng.normal(size=d);ly=-0.5*y@y
            if np.log(rng.random())<ly-l:x,l=y,ly;a+=1
            out[i]=x[0]
        acc.append(a/n);es.append(ess(out)/n)
    ax.plot(acc,es,ls,color=c,marker='o',ms=3,label=f'$d={d}$')
ax.axvline(0.234,color='g',lw=0.8,ls=':');ax.set_xlabel('acceptance rate');ax.set_ylabel('ESS per iteration');ax.legend()
ax=axs[1];d=50;sd=np.logspace(0,-1,d);Si=1/sd**2;lp=lambda x:-0.5*np.sum(Si*x*x);gr=lambda x:-Si*x
def hmc(n,eps,L):
    x=rng.normal(size=d)*sd;out=np.empty(n)
    for i in range(n):
        p=rng.normal(size=d);x0=x.copy();H0=-lp(x)+0.5*p@p;p=p+0.5*eps*gr(x)
        for l in range(L):
            x=x+eps*p
            if l<L-1:p=p+eps*gr(x)
        p=p+0.5*eps*gr(x)
        if not np.log(rng.random())<H0-(-lp(x)+0.5*p@p):x=x0
        out[i]=x[0]
    return out
def rwm(n,st):
    x=rng.normal(size=d)*sd;l=lp(x);out=np.empty(n)
    for i in range(n):
        y=x+st*rng.normal(size=d);ly=lp(y)
        if np.log(rng.random())<ly-l:x,l=y,ly
        out[i]=x[0]
    return out
h=hmc(300,0.15,20);r=rwm(6000,0.03)
ax.plot(np.arange(300),h,'r-',lw=0.8,label='HMC (300 iterations, 20 gradients each)');ax.plot(np.arange(300),r[:300*20:20] if False else r[::20][:300],'k-',lw=0.8,label='random walk (same cost, thinned $\\times20$)')
ax.set_xlabel('gradient-evaluation budget / 20');ax.set_ylabel('$x_1$ (slowest coordinate)');ax.set_ylim(-2.2,3.2);ax.legend(fontsize=7,loc='upper center',ncol=1)
fig.tight_layout();fs.save(fig,'ch33_ml_mcmc',params={'d':[1,10,50],'hmc':'eps0.15 L20','rwm step':0.03})
