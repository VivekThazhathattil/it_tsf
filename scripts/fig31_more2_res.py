"""ch31 more2: scalar grid requirements vs Schmidt number and fraction of chi resolved vs pixel size."""
from figstyle import *
Sc=np.logspace(-1,3.5,200)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].loglog(Sc,np.maximum(Sc,1)**0.5,'k-',label=r'points per direction, $N_\theta/N_u$');ax[0].loglog(Sc,np.maximum(Sc,1)**1.5,'r--',label=r'total points, $(N_\theta/N_u)^3$')
for s,m in [(0.7,'o'),(7,'s'),(700,'^'),(2000,'v')]:
    ax[0].loglog([s],[max(s,1)**1.5],'b'+m)
ax[0].set_xlabel(r'$\mathrm{Sc}$');ax[0].set_ylabel('factor relative to the flow grid');ax[0].legend(fontsize=8)
x=np.logspace(-0.5,1.2,200);ax[1].semilogx(x,1-np.exp(-(np.pi/x)**2),'k-');ax[1].axvline(2,color='r',ls='--')
ax[1].set_xlabel(r'pixel size / $\eta_B$');ax[1].set_ylabel(r'fraction of $\chi$ resolved');ax[1].set_xlim(0.3,15)
fig.tight_layout();save(fig,'ch31_more2_res',params=dict(model='E=chi/(gk)exp(-Dk^2/g), kmax=pi/dx'))
for d in (1,2,4,8): print(d,1-np.exp(-(np.pi/d)**2))
for s in (0.7,7,700,2000): print(s,s**1.5, 1024*max(s,1)**.5, (1024*max(s,1)**.5)**3*4/1e12)
