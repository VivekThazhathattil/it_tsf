import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rho,mu,R,Um=1000.,1e-3,5e-3,0.2   # water, pipe radius 5 mm, centreline speed 0.2 m/s
G=4*mu*Um/R**2; Ub=Um/2; nu=mu/rho
print('G',G,'Re_D',2*R*Ub/nu,'rhoUm^2/2',0.5*rho*Um**2)
# dissipation vs pressure work, flux-weighted KE coefficient
r=np.linspace(0,R,200001); u=Um*(1-r**2/R**2); dudr=-2*Um*r/R**2
Q=np.trapezoid(2*np.pi*r*u,r); diss=np.trapezoid(mu*dudr**2*2*np.pi*r,r)
print('Q',Q,'G*Q',G*Q,'dissipation',diss,'alpha',np.trapezoid(u**3*2*np.pi*r,r)/(np.pi*R**2*Ub**3))
x=np.linspace(0,1,50); p0=0.0
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for rr,c,ls in [(0,'k','-'),(0.5,'r','--'),(0.9,'b','-.')]:
    ur=Um*(1-rr**2); ax[0].plot(x,(p0-G*x+0.5*rho*ur**2),c=c,ls=ls,label=r'$r/R=%.1f$'%rr)
ax[0].set_xlabel('$x$ (m)');ax[0].set_ylabel(r'$H=p+\frac{1}{2}\rho u^2$ (Pa)');ax[0].legend()
s=np.linspace(0,1,100)
for xx,c,ls in [(0,'k','-'),(1,'r','--')]: ax[1].plot(s,p0-G*xx+0.5*rho*(Um*(1-s**2))**2,c=c,ls=ls,label=r'$x=%d$ m'%xx)
ax[1].set_xlabel('$r/R$');ax[1].set_ylabel(r'$H$ (Pa)');ax[1].legend()
fig.tight_layout();fs.save(fig,'ch24_more4_bernoulli',params=dict(rho=rho,mu=mu,R=R,Um=Um))
