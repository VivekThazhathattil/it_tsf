import numpy as np, figstyle as fs
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
G=1e-2   # m^2/s
def rhs(t,s):
    x,y=s;d=x*x+y*y
    return [G/(4*np.pi)*x**2/(y*d),-G/(4*np.pi)*y**2/(x*d)]
x0=0.02
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for y0,c,ls in [(0.10,'k','-'),(0.05,'r','--'),(0.03,'b','-.')]:
    K=1/x0**2+1/y0**2;ymin=K**-0.5
    ev=lambda t,s:s[0]-0.15;ev.terminal=True
    sol=solve_ivp(rhs,[0,60],[x0,y0],events=ev,rtol=1e-11,atol=1e-13,dense_output=True,max_step=0.05)
    inv=1/sol.y[0]**2+1/sol.y[1]**2
    print(y0,'ymin',ymin,'num min',sol.y[1].min(),'invariant drift',np.ptp(inv)/K,'t_end',sol.t[-1])
    ax[0].plot(sol.y[0]*100,sol.y[1]*100,c=c,ls=ls,label=r'$y_0=%g$ cm'%(y0*100))
    ax[1].plot(sol.t,sol.y[1]*100,c=c,ls=ls)
ax[0].axhline(0,c='0.5',lw=0.8);ax[0].set_xlabel('$x$ (cm)');ax[0].set_ylabel('$y$ (cm)');ax[0].legend();ax[0].set_ylim(0,11)
ax[1].set_xlabel('$t$ (s)');ax[1].set_ylabel('$y$ (cm)')
fig.tight_layout();fs.save(fig,'ch25_more4_dipole',params=dict(G=G,x0=x0))
