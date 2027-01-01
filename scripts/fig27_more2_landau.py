"""Amplitude (Landau) equation of the Lorenz/convection model near r=1 versus the full system."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import solve_ivp
s,b=10.,8/3
def full(t,q,r): x,y,z=q; return [s*(y-x),r*x-y-x*z,x*y-b*z]
def red(t,x,r): return s/(s+1)*((r-1)*x-x**3/b)
fig,ax=plt.subplots(1,2,figsize=(8.8,3.4)); T=np.linspace(0,60,1500)
for r,ls,c in ((1.05,'-','k'),(1.2,'--','r'),(1.5,'-.','b')):
    x0=0.05; f=solve_ivp(full,[0,60],[x0,x0,x0**2/b],args=(r,),t_eval=T,rtol=1e-10,atol=1e-12)
    g=solve_ivp(red,[0,60],[x0],args=(r,),t_eval=T,rtol=1e-10,atol=1e-12)
    xs=np.sqrt(b*(r-1)); ax[0].plot(T,f.y[0]/xs,c+ls,label=r'full, $r=%g$'%r); ax[0].plot(T,g.y[0]/xs,c+':',lw=1.0)
    lam=(-(s+1)+np.sqrt((s+1)**2+4*s*(r-1)))/2; print(r,'lambda exact',lam,'reduced',s*(r-1)/(s+1),'final x/xs',f.y[0,-1]/xs,g.y[0,-1]/xs,'max dev',np.max(abs(f.y[0]-g.y[0]))/xs)
ax[0].set_xlabel(r'time $t$ (units $1/\sigma_P$ rescaled, $\sigma_P=10$)'.replace(r' (units $1/\sigma_P$ rescaled, $\sigma_P=10$)','')); ax[0].set_ylabel(r'$x/\sqrt{b(r-1)}$'); ax[0].legend(loc='lower right',fontsize=8)
rr=np.linspace(0,0.5,100); lam=(-(s+1)+np.sqrt((s+1)**2+4*s*rr))/2
ax[1].plot(rr,lam,'k-',label='exact growth rate at origin'); ax[1].plot(rr,s*rr/(s+1),'r--',label=r'$\sigma(r-1)/(\sigma+1)$')
ax[1].plot(rr,np.sqrt(b*rr),'b-.',label=r'saturated amplitude $\sqrt{b(r-1)}$'); ax[1].set_xlabel(r'$r-1$'); ax[1].set_ylabel('rate or amplitude'); ax[1].legend(fontsize=8)
fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch27_more2_landau',params=dict(sigma=s,b=b))
