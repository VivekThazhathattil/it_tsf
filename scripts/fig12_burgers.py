from figstyle import *
from scipy.special import jv
# inviscid Burgers u_t+u u_x=0, u0=A sin(kx): Fubini series u/A=2 sum J_n(n s)/(n s) sin(n k x), s=A k t<1
x=np.linspace(0,2*np.pi,1000)
def u_ex(s,xx):  # characteristics, pre-shock, solve x=x0+s*sin(x0)
    from scipy.optimize import brentq
    return np.array([np.sin(brentq(lambda x0:x0+s*np.sin(x0)-xi,xi-s-1e-9,xi+s+1e-9)) for xi in xx])
fig,ax=plt.subplots(1,2,figsize=(8.4,3.1))
for s,c,ls in [(0,'k','-'),(0.4,'b','--'),(0.8,'m','-.'),(0.99,'r','-')]:
    ax[0].plot(x/np.pi,u_ex(s,x) if s>0 else np.sin(x),c=c,ls=ls,label=r'$Akt=%.2f$'%s)
ax[0].set_xlabel(r'$kx/\pi$'); ax[0].set_ylabel(r'$u/A$'); ax[0].set_xlim(0,2); ax[0].set_ylim(-1.1,1.1); ax[0].legend(fontsize=8,loc='lower left')
s=np.linspace(1e-3,1,300)
for n,c,ls in [(1,'k','-'),(2,'r','--'),(3,'b','-.'),(4,'m',':'),(6,'g',(0,(5,1,1,1,1,1)))]:
    ax[1].semilogy(s,2*np.abs(jv(n,n*s))/(n*s),c=c,ls=ls,label=r'$n=%d$'%n)
ax[1].semilogy(s,s/2*0+ (s/2)*(0.5)*0+1e-9,alpha=0)
ax[1].set_xlabel(r'$Akt$'); ax[1].set_ylabel(r'amplitude $|\hat u_n|/A$ '); ax[1].set_ylim(1e-4,1.5); ax[1].legend(fontsize=8,loc='lower right')
print('check: dt coefficient at t=0 of 2k-mode =',-0.5,'(A^2 k/2); Fubini n=2 small s:',2*jv(2,2*0.01)/(2*0.01),' s/2 =',0.01/2)
n=np.arange(1,200); print('n^(-4/3) at s=1: a_n*n^(4/3)=',(2*jv(n,n*1.0)/(n))[[10,50,100,150]]*n[[10,50,100,150]]**(4/3))
fig.tight_layout(); save(fig,'ch12_burgers_harmonics',params=dict(series='Fubini',shock_time='1/(Ak)'))
