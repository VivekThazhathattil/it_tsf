import numpy as np, matplotlib.pyplot as plt, figstyle
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
# left: unit square (X in[0,1]^2) deformed by simple shear x=X+g Y, plus pure strain
sq=np.array([[0,0],[1,0],[1,1],[0,1],[0,0]]).T
for g,ls,c in [(0,'-','k'),(1,'--','r'),(2,'-.','b')]:
    F=np.array([[1,g],[0,1]]); p=F@sq; ax[0].plot(p[0],p[1],ls=ls,color=c,label=f'$\\gamma t={g}$')
e=0.7; F=np.diag([np.exp(e),np.exp(-e)]); p=F@sq; ax[0].plot(p[0],p[1],ls=':',color='g',label='strain $\\epsilon t=0.7$')
ax[0].set_aspect('equal'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y$'); ax[0].legend(loc='upper left',fontsize=7,ncol=2); ax[0].set_xlim(-0.2,4.2); ax[0].set_ylim(-0.1,2.0)
t=np.linspace(0,6,200)
ax[1].semilogy(t,np.sqrt(1+t**2),'k-',label='simple shear, $\\sqrt{1+(\\gamma t)^2}$')
ax[1].semilogy(t,np.exp(0.5*t),'r--',label='pure strain, $\\mathrm{e}^{\\epsilon t}$, $\\epsilon/\\gamma=0.5$')
ax[1].semilogy(t,np.exp(0.5*t)*0+1,'b:',label='rotation (no stretching)')
ax[1].set_xlabel('$\\gamma t$'); ax[1].set_ylabel('length ratio $|\\mathrm{d}\\mathbf{x}|/|\\mathrm{d}\\mathbf{X}|$'); ax[1].legend(loc='upper left',fontsize=8)
fig.subplots_adjust(wspace=0.4); figstyle.save(fig,'ch24_more2_stretch')
# checks
g=2.0; F=np.array([[1,g],[0,1]]); N=np.array([0,1.]); dS0=1; J=np.linalg.det(F); n=J*np.linalg.inv(F).T@N; print('J',J,'nanson',n)
