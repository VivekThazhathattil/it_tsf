from figstyle import *
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(1); nu=1.5e-5; Uinf=30.; ut_true=1.0; delta=0.02
def reich(yp,k=0.41): return np.log(1+k*yp)/k+7.8*(1-np.exp(-yp/11)-yp/11*np.exp(-yp/3))
y=np.geomspace(3e-4,0.003*10,18)*1.0; yp=y*ut_true/nu; keep=(yp>20)&(yp<0.3*delta*ut_true/nu); y=y[keep]; yp=yp[keep]
U=ut_true*reich(yp)*(1+0.004*rng.standard_normal(yp.size)); print('n',y.size,'y+ range',yp.min(),yp.max(),'Cf true',2*(ut_true/Uinf)**2)
def fit(k,B,lo=30,hi=300):
    def cost(ut):
        yy=y*ut/nu; m=(yy>lo)&(yy<hi); return np.sum((U[m]/ut-(np.log(yy[m])/k+B))**2)
    r=minimize_scalar(cost,bounds=(0.5,1.5),method='bounded'); return r.x
for (k,B) in [(0.41,5.0),(0.41,5.2),(0.38,4.1),(0.41,5.6)]: ut=fit(k,B); print(k,B,'u_tau',ut,'Cf',2*(ut/Uinf)**2)
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9)); ut=fit(0.41,5.0)
ax[0].semilogx(y*ut_true/nu,U/ut_true,'ko',ms=3,label='synthetic data')
yy=np.geomspace(5,300,100); ax[0].semilogx(yy,np.log(yy)/0.41+5.0,'r--',label=r'fitted log law')
ax[0].semilogx(yy[yy<12],yy[yy<12],'b:',label=r'$u^+=y^+$'); ax[0].set_xlabel(r'$y^+=y\,u_\tau/\nu$'); ax[0].set_ylabel(r'$u^+=u/u_\tau$'); ax[0].legend(fontsize=8,loc='lower right')
Bs=np.linspace(4.4,5.8,15); ax[1].plot(Bs,[fit(0.41,B)/ut_true for B in Bs],'k'); ax[1].axhline(1,color='0.6',lw=0.6); ax[1].set_xlabel(r'assumed intercept $B$'); ax[1].set_ylabel(r'fitted $u_\tau$ / true $u_\tau$')
fig.tight_layout(); save(fig,'ch26_more_clauser',params=dict(note='synthetic Reichardt profile with 0.4% noise; seed 1'))
