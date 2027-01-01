from figstyle import *
n=np.logspace(0.5,6,200); z=1.96; r=n*1.0
bf=np.sqrt(1+r)*np.exp(-z**2/2*r/(1+r)); post=bf/(1+bf)
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.semilogx(n,post,'k-',label=r'$\Pr(H_0\mid{\rm data})$ at fixed $z=1.96$')
ax.axhline(0.05,color='r',ls='--',label=r'$p$-value $=0.05$ (constant)')
ax.axhline(0.5,color='b',ls=':',label='prior $0.5$')
for nn in (10,100,1e4,1e6):
    b=np.sqrt(1+nn)*np.exp(-z**2/2*nn/(1+nn)); ax.plot([nn],[b/(1+b)],'ko',ms=4)
ax.set_xlabel('sample size $n$ ($\\sigma=\\tau=1$)'); ax.set_ylabel(r'posterior probability of $H_0$')
ax.set_ylim(0,1); ax.set_yticks([0.05,0.5,1]); ax.legend(loc='upper left',fontsize=7,bbox_to_anchor=(0,0.9))
save(fig,'ch03_lindley',params=dict(z=z,sigma=1,tau=1,prior=0.5))
