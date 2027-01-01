import numpy as np, matplotlib.pyplot as plt, figstyle
from scipy.integrate import solve_ivp
mu=0.1;R=0.025;F=10.;h0=1e-3
k=2*F/(3*np.pi*mu*R**4)
s=solve_ivp(lambda t,h:[-k*h[0]**3],[0,1e4],[h0],events=lambda t,h:h[0]-1e-5,rtol=1e-10,atol=1e-14,dense_output=True)
t_num=s.t_events[0][0]; t_th=(1/(1e-5)**2-1/h0**2)/(2*k); print('t to 10um numeric',t_num,'analytic',t_th)
t=np.logspace(-3,3,400); h=(1/h0**2+2*k*t)**-0.5
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
ax[0].loglog(t,h*1e6,'k-',label='$h(t)$ (viscous, load $F=10$ N)'); ax[0].loglog(t,h0*1e6*(1-0.0*t)*np.ones_like(t)*np.nan,'r')
ax[0].loglog(t[t>5],(2*k*t[t>5])**-0.5*1e6,'r--',label='late time $\\propto t^{-1/2}$'); ax[0].set_xlabel('time $t$ (s)'); ax[0].set_ylabel('film thickness $h$ ($\\mu$m)'); ax[0].legend(fontsize=8,loc='lower left')
r=np.linspace(0,1,200)
for hh,ls,c in [(1e-3,'-','k'),(1e-4,'--','r'),(1e-5,'-.','b')]:
    V=k*hh**3; p=3*mu*V*R**2*(1-r**2)/hh**3; ax[1].plot(r,p/1e3,ls=ls,color=c,label=f'$h={hh*1e6:.0f}\\ \\mu$m')
ax[1].set_xlabel('$r/R$'); ax[1].set_ylabel('gauge pressure $p$ (kPa)'); ax[1].legend(fontsize=8)
fig.subplots_adjust(wspace=0.35); figstyle.save(fig,'ch26_more2_squeeze',params=dict(mu=mu,R=R,F=F,h0=h0))
print('peak p kPa (any h)',3*mu*k*R**2/1e3,'  check 2F/(pi R^2)=',2*F/(np.pi*R**2)/1e3,'Re_h at h=0.1mm',1000*k*(1e-4)**3*1e-4/mu)
