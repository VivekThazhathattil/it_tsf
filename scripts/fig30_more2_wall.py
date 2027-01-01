"""ch30 more2: stress balance near the wall and y^3 vs y^4 behaviour of the van Driest mixing-length Reynolds stress."""
from figstyle import *
Ret=395.; kap=0.41; A=26.
yp=np.logspace(-1,np.log10(Ret),600); tau=1-yp/Ret; D=1-np.exp(-yp/A); l2=(kap*yp*D)**2
S=(-1+np.sqrt(1+4*l2*tau))/(2*l2); uv=tau-S
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].semilogx(yp,S,'k-',label=r'viscous $\mathrm{d}U^+/\mathrm{d}y^+$');ax[0].semilogx(yp,uv,'r--',label=r"Reynolds $-\overline{u'v'}^+$");ax[0].semilogx(yp,tau,'b:',label=r'total $1-y^+/Re_\tau$')
ax[0].set_xlabel(r'$y^+$');ax[0].set_ylabel('stress (units of $\\tau_w$)');ax[0].legend(fontsize=8,loc='center left')
m=yp<30;ax[1].loglog(yp[m],uv[m],'k-',label='van Driest model')
for p,c,ls in [(3,'r','--'),(4,'b','-.')]:
    i=np.argmin(abs(yp-1.));c0=uv[np.argmin(abs(yp-0.5))]/0.5**p; ax[1].loglog(yp[m],c0*yp[m]**p,c+ls,label=r'$\propto y^{+%d}$'%p)
ax[1].set_xlabel(r'$y^+$');ax[1].set_ylabel(r"$-\overline{u'v'}^+$ (model)");ax[1].legend(fontsize=8)
fig.tight_layout();save(fig,'ch30_more2_wall',params=dict(Ret=Ret,kappa=kap,Aplus=A))
sl=np.gradient(np.log(uv),np.log(yp)); print('slope at y+=0.5,2,5,10',[round(float(np.interp(v,yp,sl)),2) for v in (0.5,2,5,10)])
for v in (1,3,5,10,30): print(v,'visc frac',np.interp(v,yp,S)/np.interp(v,yp,tau),'uv',np.interp(v,yp,uv))
