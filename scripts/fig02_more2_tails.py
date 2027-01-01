from figstyle import *
from scipy.stats import t as T, norm
from scipy.integrate import quad
def dens(nu):
    sc=np.sqrt((nu-2)/nu); return lambda x: T.pdf(x/sc,nu)/sc   # unit variance
def Dtn(nu):
    f=dens(nu); return quad(lambda x:f(x)*(np.log(f(x))-norm.logpdf(x)),-np.inf,np.inf,limit=500)[0] if False else quad(lambda x:f(x)*(np.log(f(x))-norm.logpdf(x)),-2000,2000,points=[0],limit=1000)[0]
def Dnt(nu):
    f=dens(nu); return quad(lambda x:norm.pdf(x)*(norm.logpdf(x)-np.log(f(x))),-40,40,points=[0],limit=500)[0]
nus=np.array([2.5,3,4,5,6,8,10,15,20,30,50]); A=[Dtn(n) for n in nus]; B=[Dnt(n) for n in nus]
for n,a,b in zip(nus,A,B): print(n,round(a/np.log(2),4),round(b/np.log(2),4))
print('kurt t5 excess',6/(5-4))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9)); x=np.linspace(-8,8,801)
ax[0].semilogy(x,norm.pdf(x),'k',label='Gaussian'); 
for nu,c,ls in [(5,'r','--'),(3,'b','-.')]: ax[0].semilogy(x,dens(nu)(x),color=c,ls=ls,label=rf'Student-$t$, $\nu={nu}$ (unit variance)')
ax[0].set_ylim(1e-7,1); ax[0].set_xlabel(r'$u/\sigma$'); ax[0].set_ylabel('PDF'); ax[0].legend(fontsize=7,loc='lower center')
ax[1].loglog(nus,np.array(A)/np.log(2),'k-o',ms=3,label=r'$D(t_\nu\|\mathrm{N})$'); ax[1].loglog(nus,np.array(B)/np.log(2),'r--s',ms=3,label=r'$D(\mathrm{N}\|t_\nu)$'); ax[1].loglog(nus,2.5/nus**2*0+0.0,alpha=0)
ax[1].set_xlabel(r'degrees of freedom $\nu$'); ax[1].set_ylabel('bits per sample'); ax[1].legend(fontsize=7.5)
fig.tight_layout(); save(fig,'ch02_more2_tails')
