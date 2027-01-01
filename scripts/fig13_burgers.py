from figstyle import *
from scipy.special import jv
from scipy.optimize import brentq
# (a) inviscid Burgers: profiles from characteristics; (b) Fubini harmonic amplitudes
A,k=1.0,1.0; x=np.linspace(0,2*np.pi,801)
def sol(x,t):
    return np.array([brentq(lambda u: u-A*np.sin(k*(xi-u*t)),-A-1e-9,A+1e-9) for xi in x])
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
for i,s in enumerate([0,0.4,0.8,0.98]):
    ax[0].plot(x,sol(x,s/(k*A)),color=list(C.values())[i],ls=LS[i],label=r'$\sigma=%.2f$'%s)
ax[0].set_xlabel(r'$kx$');ax[0].set_ylabel(r'$u/A$');ax[0].set_xlim(0,2*np.pi);ax[0].set_xticks([0,np.pi,2*np.pi]);ax[0].set_xticklabels(['0.00','3.14','6.28'])
ax[0].legend(loc='upper right',fontsize=8)
sg=np.linspace(1e-3,1,300)
for n in range(1,6):
    ax[1].plot(sg,2*jv(n,n*sg)/(n*sg),color=list(C.values())[(n-1)%6],ls=LS[(n-1)%6],label=r'$n=%d$'%n)
ax[1].set_xlabel(r'$\sigma=kAt$');ax[1].set_ylabel(r'$|\hat u_n|/A$');ax[1].set_xlim(0,1);ax[1].set_ylim(0,1);ax[1].legend(fontsize=8)
fig.tight_layout();save(fig,'ch13_burgers_harmonics',params=dict(A=A,k=k,n_max=5))
# check Fubini vs characteristics
xs=np.linspace(0,2*np.pi,200);s=0.7;u1=sol(xs,s);u2=sum(2*(-1)**(n+1)*jv(n,n*s)/(n*s)*np.sin(n*xs) for n in range(1,200))
print('Fubini max err',abs(u1-u2).max())
