import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.stats as st, figstyle as fs
import matplotlib.pyplot as plt
rng=np.random.default_rng(3)
# 1 Cauchy
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
x=np.linspace(-8,8,801)
ax[0].plot(x,st.cauchy.pdf(x),'k-',label='Cauchy $\\gamma=1$');ax[0].plot(x,st.norm.pdf(x,scale=1.0),'r--',label='Gaussian $\\sigma=1$')
ax[0].plot(x,st.norm.pdf(x,scale=1.4826),'b-.',label='Gaussian, same quartiles');ax[0].set_xlabel('$x$');ax[0].set_ylabel('probability density');ax[0].legend()
n=10**5;k=np.arange(1,n+1)
for i,(c,l) in enumerate(zip('kr',['-','--'])): ax[1].semilogx(k,np.cumsum(rng.standard_cauchy(n))/k,c+l,lw=1,label='Cauchy' if i==0 else None)
ax[1].semilogx(k,np.cumsum(rng.standard_normal(n))/k,'b-.',lw=1,label='Gaussian');ax[1].set_ylim(-6,14)
ax[1].set_xlabel('number of samples $n$');ax[1].set_ylabel('running mean $\\bar X_n$');ax[1].legend(loc='upper center',ncol=2)
fig.tight_layout();fs.save(fig,'ch20_note_cauchy',params=dict(n=n,seed=3))
# 2 tails
fig,ax=plt.subplots(figsize=(5.2,3.4));x=np.logspace(-1,3,400);s=np.sqrt(3)/np.pi
ax.loglog(x,2*st.norm.sf(x),'k-',label='Gaussian $\\sigma=1$')
ax.loglog(x,2*st.logistic.sf(x,scale=s),'r--',label='logistic, $\\sigma=1$')
ax.loglog(x,2*st.t.sf(x*np.sqrt(3),3),'b-.',label='Student $t_3$, $\\sigma=1$')
ax.loglog(x,2*st.cauchy.sf(x),'c:',label='Cauchy $\\gamma=1$')
ax.loglog(x,np.where(x>=1,x**-1.5,np.nan),'m-',lw=1,label='Pareto $x_m=1,\\alpha=1.5$ (one-sided)')
ax.set_ylim(1e-12,3);ax.set_xlabel('$x$');ax.set_ylabel('$\\Pr(|X|>x)$');ax.legend(loc='lower left',fontsize=8)
fs.save(fig,'ch20_note_tails',params={})
# 3 SA
f=lambda x:0.05*x**2+np.sin(3*x)+0.5*np.sin(7*x)
def sa(sched,x0=8.,N=6000,rng=rng):
    x=x0;best=x;tr=[]
    for t in range(N):
        T=sched(t);y=x+rng.normal(0,0.5);d=f(y)-f(x)
        if d<0 or rng.random()<np.exp(-d/T): x=y
        tr.append(x)
    return np.array(tr)
xg=np.linspace(-10,10,4001);gm=xg[np.argmin(f(xg))]
cool=lambda t:2.0*0.9985**t+1e-3;quench=lambda t:1e-3
R=200;ok=[];okq=[]
for r in range(R):
    ok.append(abs(sa(cool)[-1]-gm)<0.3);okq.append(abs(sa(quench)[-1]-gm)<0.3)
print('SA success',np.mean(ok),'quench',np.mean(okq),'gm',gm,f(gm))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(xg,f(xg),'k-');t1=sa(cool);t2=sa(quench)
ax[0].plot(t1[::300],f(t1[::300]),'ro',ms=3,label='annealing');ax[0].plot(t2[-1],f(t2[-1]),'bs',label='quench (end)')
ax[0].set_xlabel('$x$');ax[0].set_ylabel('energy $E(x)$');ax[0].legend()
ax[1].plot(t1,'r-',lw=.6,label='annealing');ax[1].plot(t2,'b--',lw=.8,label='quench');ax[1].set_xlabel('iteration');ax[1].set_ylabel('$x$');ax[1].legend()
fig.tight_layout();fs.save(fig,'ch22_note_sa',params=dict(N=6000,success=float(np.mean(ok)),quench=float(np.mean(okq))))
# 4 KL
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1));t=np.linspace(0,1,300)
for k,(c,l) in enumerate(zip('krb',['-','--','-.']),1): ax[0].plot(t,np.sqrt(2)*np.sin((k-.5)*np.pi*t),c+l,label=f'$\\phi_{k}$')
ax[0].set_xlabel('$t$');ax[0].set_ylabel('eigenfunction');ax[0].legend()
K=np.arange(1,9);lam=1/((K-.5)**2*np.pi**2)
ax[1].plot(K,np.cumsum(lam)/0.5,'ko-');ax[1].set_xlabel('number of retained modes $K$');ax[1].set_ylabel('fraction of variance');ax[1].set_ylim(0.7,1.0)
fig.tight_layout();fs.save(fig,'ch32_note_kl',params={})
