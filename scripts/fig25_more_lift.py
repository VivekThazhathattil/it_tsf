from figstyle import *
th=np.linspace(0,2*np.pi,721)
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9))
for kap,ls,c in zip([0,1,2],LS,'krb'):
    Cp=1-(2*np.sin(th)+kap)**2; ax[0].plot(np.degrees(th),Cp,color=c,ls=ls,label=rf'$\kappa={kap}$')
    Cl=-np.trapezoid(Cp*np.sin(th),th)/2   # lift per (rho U^2 a) = -1/2 int Cp sin th dth
    print('kappa',kap,'L/(rho U^2 a)',Cl,'expected',2*np.pi*kap)
ax[0].set_xlabel(r'$\theta$ (deg), $\theta=90^\circ$ is the top'); ax[0].set_ylabel(r'$C_p$'); ax[0].set_xticks([0,90,180,270,360]); ax[0].legend(fontsize=8,loc='lower right')
a=1; kap=1.0; x=np.linspace(-3,3,400); X,Y=np.meshgrid(x,x); R=np.hypot(X,Y); T=np.arctan2(Y,X)
psi=np.sin(T)*(R-a**2/R)+kap*a*np.log(R/a); psi=np.where(R<a,np.nan,psi)
ax[1].contour(X,Y,psi,levels=np.linspace(-3,3,25),colors='k',linewidths=0.6); ax[1].contour(X,Y,psi,levels=[0],colors='r',linewidths=1.0)
t=np.linspace(0,2*np.pi,200); ax[1].fill(np.cos(t),np.sin(t),color='0.85',ec='k'); ts=np.arcsin(-kap/2); 
ax[1].plot([np.cos(ts),np.cos(np.pi-ts)],[np.sin(ts),np.sin(np.pi-ts)],'ro',ms=4)
ax[1].set_aspect('equal'); ax[1].set_xlabel(r'$x/a$'); ax[1].set_ylabel(r'$y/a$'); ax[1].set_xlim(-3,3); ax[1].set_ylim(-3,3)
fig.tight_layout(); save(fig,'ch25_more_lift',params=dict(kappas=[0,1,2]))
