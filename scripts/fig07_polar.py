from figstyle import *
def pol(e,n):
    z=np.array([e])
    for _ in range(n):z=np.concatenate([2*z-z**2,z**2])
    return z
fig,axs=plt.subplots(1,2,figsize=(6.4,3.0))
for n,c,l in ((3,'b','--'),(6,'k','-.'),(10,'r','-')):
    z=np.sort(pol(0.5,n));axs[0].plot((np.arange(len(z))+.5)/len(z),z,color=c,ls=l,label=rf'$N=2^{{{n}}}$')
axs[0].set_xlim(0,1);axs[0].set_ylim(0,1);axs[0].set_xlabel('rank / $N$ (sorted by quality)');axs[0].set_ylabel('erasure probability');axs[0].legend(loc='upper left')
axs[0].set_xticks([0,.25,.5,.75,1]);axs[0].set_xticklabels(['0.00','0.25','0.50','0.75','1.00']);axs[0].set_yticks([0,.5,1]);axs[0].set_yticklabels(['0.0','0.5','1.0'])
for e,c,l in ((0.5,'r','-'),(0.3,'b','--')):
    ns=np.arange(0,13);good=[(pol(e,n)<1e-3).mean() for n in ns];axs[1].plot(ns,good,color=c,ls=l,marker='o',ms=3,label=rf'$\epsilon={e}$')
    axs[1].axhline(1-e,color=c,ls=':',lw=.8)
axs[1].set_xlim(0,12);axs[1].set_ylim(0,0.8);axs[1].set_xlabel(r'$n=\log_2 N$');axs[1].set_ylabel(r'fraction "good" ($<10^{-3}$)');axs[1].legend(loc='upper left')
axs[1].set_xticks([0,3,6,9,12]);axs[1].set_yticks([0,.2,.4,.6,.8]);axs[1].set_yticklabels(['0.0','0.2','0.4','0.6','0.8'])
fig.tight_layout();save(fig,'ch07_polar',params=dict(channel='BEC',eps=[0.5,0.3]))
for e in (.5,.3):print(e,[round((pol(e,n)<1e-3).mean(),3) for n in (6,10,12)],'sum of Z',pol(e,10).mean())
