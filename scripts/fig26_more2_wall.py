import numpy as np, matplotlib.pyplot as plt, figstyle
from scipy.optimize import brentq
kap=0.40;B=5.5
yp=np.logspace(-1,4,600)
def spalding_u(y):
    f=lambda u: u+np.exp(-kap*B)*(np.exp(kap*u)-1-kap*u-(kap*u)**2/2-(kap*u)**3/6)-y
    return brentq(f,1e-6,60)
us=np.array([spalding_u(y) for y in yp])
fig,ax=plt.subplots(1,2,figsize=(7.2,3.3))
ax[0].semilogx(yp,us,'k-',label='Spalding composite')
ax[0].semilogx(yp[yp<12],yp[yp<12],'r--',label='$u^+=y^+$')
ax[0].semilogx(yp[yp>8],np.log(yp[yp>8])/kap+B,'b-.',label='$u^+=\\kappa^{-1}\\ln y^++B$')
ax[0].set_ylim(0,26); ax[0].set_xlabel('$y^+=yu_\\tau/\\nu$'); ax[0].set_ylabel('$u^+=u/u_\\tau$'); ax[0].legend(fontsize=8,loc='upper left')
# diagnostic function y+ du+/dy+ : -> 1/kappa in log layer
dud=np.gradient(us,np.log(yp)); ax[1].semilogx(yp,dud,'k-'); ax[1].axhline(1/kap,color='r',ls='--',label='$1/\\kappa=2.5$'); ax[1].axhline(0,color='0.5',lw=0.5)
ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel('$y^+\\,\\mathrm{d}u^+/\\mathrm{d}y^+$'); ax[1].legend(loc='upper left'); ax[1].set_ylim(0,4.5)
fig.subplots_adjust(wspace=0.3); figstyle.save(fig,'ch26_more2_wall',params=dict(kappa=kap,B=B))
print('u+ at y+=5,30,1000',[spalding_u(v) for v in (5,30,1000)],'log law at 30,1000',np.log(30)/kap+B,np.log(1000)/kap+B)
