import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import solve_ivp
n=lambda x:1+x
def run(om):
    yw=lambda x: n(x)**-.5*np.cos(om*(x+x*x/2))
    dyw=lambda x:(-.5*n(x)**-1.5)*np.cos(om*(x+x*x/2))-n(x)**-.5*np.sin(om*(x+x*x/2))*om*n(x)
    s=solve_ivp(lambda x,y:[y[1],-om**2*n(x)**2*y[0]],[0,1],[yw(0),dyw(0)],rtol=1e-11,atol=1e-12,dense_output=True)
    xs=np.linspace(0,1,4001); return xs,s.sol(xs)[0],yw(xs)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
xs,y,w=run(10)
ax[0].plot(xs,y,'k-',label='exact (numerical)'); ax[0].plot(xs,w,'r--',label='WKB'); ax[0].plot(xs,n(xs)**-.5,'b:',label=r'envelope $n^{-1/2}$')
ax[0].set_xlabel(r'$x$'); ax[0].set_ylabel(r'$y$'); ax[0].set_ylim(-1,1.75); ax[0].legend(loc='upper right',fontsize=8)
oms=np.array([5,10,20,40,80,160]); err=[np.abs(run(o)[1]-run(o)[2]).max() for o in oms]
ax[1].loglog(oms,err,'ko-',label='max error of WKB'); ax[1].loglog(oms,0.1/oms,'r--',label=r'$0.1/\omega$')
ax[1].set_xlabel(r'$\omega$ (wavenumber scale, $\epsilon\sim1/\omega$)'); ax[1].set_ylabel('error'); ax[1].legend(fontsize=8)
print(list(zip(oms,err)))
fs.save(fig,'ch27_ps_wkb',params=dict(eq="y''+omega^2(1+x)^2 y=0"))
