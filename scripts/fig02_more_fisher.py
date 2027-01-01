from figstyle import *
from scipy.special import xlogy
def D(p,q): return xlogy(p,p/q)+xlogy(1-p,(1-p)/(1-q))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
for th,c,ls in ((0.1,'k','-'),(0.5,'r','--')):
    d=np.linspace(-0.09,0.09,400); d=d[(th+d>0)&(th+d<1)]
    ax[0].plot(d,D(th,th+d),c,ls=ls,label=r'exact, $\theta=%.1f$'%th); ax[0].plot(d,0.5*d**2/(th*(1-th)),c,ls=':',lw=1)
ax[0].set_xlabel(r'$\delta$'); ax[0].set_ylabel(r'$D(P_\theta\|P_{\theta+\delta})$ [nat]'); ax[0].legend(fontsize=8,loc='upper center'); ax[0].set_ylim(0,0.15)
t=np.linspace(0.01,0.99,400); ax[1].semilogy(t,1/(t*(1-t)),'b'); ax[1].set_xlabel(r'$\theta$'); ax[1].set_ylabel(r'Fisher information $I(\theta)$')
fig.tight_layout(); save(fig,'ch02_more_fisher')
th,dl=0.1,0.02; I=1/(th*(1-th)); print('I',I,'D quad',0.5*I*dl**2,'D exact',D(th,th+dl),'D rev',D(th+dl,th),'n for e^-n D=1e-3',np.log(1e3)/D(th,th+dl),'CR var n=1000',1/(1000*I),np.sqrt(1/(1000*I)))
