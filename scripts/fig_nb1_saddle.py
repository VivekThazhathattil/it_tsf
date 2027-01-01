import numpy as np, matplotlib.pyplot as plt, figstyle as fs
fig,ax=plt.subplots(1,2,figsize=(8.6,4.4))
x=np.linspace(-1,1,400)
for f,c,l,lab in [(x**2,'k','-',r'$x^2$ (minimum)'),(x**3,'r','--',r'$x^3$ (stationary inflection)'),(x**4,'b','-.',r'$x^4$ (minimum, $f^{\prime\prime}(0)=0$)'),(np.sin(3*x)/3,'g',':',r'$\sin(3x)/3$ (inflection, $f^{\prime}\neq0$)')]:
    ax[0].plot(x,f,c=c,ls=l,label=lab)
ax[0].set_xlabel(r'$x$'); ax[0].set_ylabel(r'$f(x)$'); ax[0].set_ylim(-1,1.1); ax[0].legend(loc='upper center',bbox_to_anchor=(0.5,-0.18),fontsize=8)
g=np.linspace(-1,1,201); X,Y=np.meshgrid(g,g); Z=X**2-Y**2
ax[1].contour(X,Y,Z,levels=np.linspace(-0.9,0.9,10),colors='k',linewidths=0.6)
ax[1].plot([-1,1],[0,0],'b-.',label=r'eigenvector $e_1$, $\lambda_1=+2$'); ax[1].plot([0,0],[-1,1],'r--',label=r'eigenvector $e_2$, $\lambda_2=-2$')
ax[1].plot(0,0,'ko'); ax[1].set_xlabel(r'$x$'); ax[1].set_ylabel(r'$y$'); ax[1].set_aspect('equal'); ax[1].legend(loc='upper center',bbox_to_anchor=(0.5,-0.18),fontsize=8)
fig.tight_layout(); fs.save(fig,'ch23_note_nb1_saddle',source_data=['analytic'],params={})
