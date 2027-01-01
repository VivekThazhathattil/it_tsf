import sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
fig,axs=plt.subplots(1,3,figsize=(7.2,2.5),sharey=True)
th=np.linspace(0,2*np.pi,400)
for ax,(ph,lab) in zip(axs,[(0,r'$\varphi=0$'),(np.pi/4,r'$\varphi=\pi/4$'),(np.pi/2,r'$\varphi=\pi/2$')]):
    u=np.cos(th);v=np.cos(th+ph)
    ax.plot(u,v,'k-');ax.plot(np.cos(th[::50]),np.cos(th[::50]+ph),'ro',ms=3)
    ax.set_aspect('equal');ax.set_xlim(-1.2,1.2);ax.set_ylim(-1.2,1.2);ax.set_xlabel(r'$u$')
    ax.text(0,1.05,lab+r', $\rho_{uv}=%.2f$'%np.cos(ph),ha='center',fontsize=9)
    ax.set_ylim(-1.2,1.25)
axs[0].set_ylabel(r'$v$')
fig.subplots_adjust(wspace=0.12)
fs.save(fig,'ch10_cp_scatter',params=dict(phi=[0,np.pi/4,np.pi/2]))
