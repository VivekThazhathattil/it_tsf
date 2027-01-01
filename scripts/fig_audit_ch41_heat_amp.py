import numpy as np, datetime, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':9,'axes.linewidth':0.8,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True})
th=np.linspace(0,np.pi,400);s=np.sin(th/2)**2
fig,ax=plt.subplots(1,2,figsize=(7.2,2.9))
for r,c,ls in[(0.1,'k','-'),(0.25,'r','--'),(0.5,'b','-.'),(0.6,'c',':')]: ax[0].plot(th,1-4*r*s,c,ls=ls,label=f'$r={r}$')
ax[0].axhline(-1,color='0.5',lw=0.6);ax[0].axhline(1,color='0.5',lw=0.6)
ax[0].set_xlabel(r'$\theta=k\Delta x$');ax[0].set_ylabel(r'$G_{\rm FTCS}(\theta)$')
ax[0].set_xticks([0,np.pi/2,np.pi]);ax[0].set_xticklabels(['0',r'$\pi/2$',r'$\pi$']);ax[0].set_yticks([-1.4,-1,0,1]);ax[0].legend(frameon=False,fontsize=8,loc='lower left')
r=np.linspace(0,3,400)
ax[1].plot(r,1-4*r,'k-',label='FTCS');ax[1].plot(r,1/(1+4*r),'r--',label='BTCS');ax[1].plot(r,(1-2*r)/(1+2*r),'b-.',label='CN')
ax[1].axhline(-1,color='0.5',lw=0.6);ax[1].axhline(1,color='0.5',lw=0.6);ax[1].axvline(0.5,color='0.5',lw=0.6,ls=':')
ax[1].set_ylim(-3,1.3);ax[1].set_xlabel(r'$r=\alpha\Delta t/\Delta x^2$');ax[1].set_ylabel(r'$G(\theta=\pi)$');ax[1].set_xticks([0,0.5,1,2,3]);ax[1].set_yticks([-3,-1,0,1]);ax[1].legend(frameon=False,fontsize=8)
plt.tight_layout()
meta={'Title':'ch41 heat-equation amplification factors','Subject':'script=scripts/fig_audit_ch41_heat_amp.py; r=0.1,0.25,0.5,0.6; created '+datetime.datetime.now().isoformat(timespec='seconds'),'Creator':'matplotlib'}
fig.savefig('figures/ch41_heat_amp.pdf',metadata=meta);fig.savefig('scripts/_tmp/ch41_heat_amp.png',dpi=110)
