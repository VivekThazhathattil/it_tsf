import numpy as np, matplotlib.pyplot as plt, figstyle, scipy.linalg as sl
def A(R): return np.array([[-1/R,0],[1,-2/R]])
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
for R,ls,c in [(100,'-','k'),(300,'--','r'),(1000,'-.','b')]:
    t=np.linspace(0,6*R,600); G=np.array([np.linalg.norm(sl.expm(A(R)*tt),2)**2 for tt in t]); ax[0].plot(t/R,G,ls=ls,color=c,label=f'$R={R}$')
    print(R,'Gmax',G.max(),'R^2/16',R**2/16,'t*/R',t[G.argmax()]/R,'ln2')
ax[0].set_yscale('log'); ax[0].set_xlabel('time $t/R$'); ax[0].set_ylabel('energy amplification $G(t)$'); ax[0].legend(); ax[0].set_ylim(1e-1,1e5)
Rv=np.logspace(1,3.5,30); Gm=[max(np.linalg.norm(sl.expm(A(R)*tt),2)**2 for tt in np.linspace(0,5*R,200)) for R in Rv]
ax[1].loglog(Rv,Gm,'k-',label='$\\max_t G$'); ax[1].loglog(Rv,Rv**2/16,'r--',label='$R^2/16$'); ax[1].set_xlabel('$R$'); ax[1].set_ylabel('$\\max_t G$'); ax[1].legend()
fig.subplots_adjust(wspace=0.35); figstyle.save(fig,'ch26_more2_transient')
