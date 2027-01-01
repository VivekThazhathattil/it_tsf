import numpy as np, figstyle as fs
from scipy.integrate import quad, solve_ivp
import matplotlib.pyplot as plt
I=quad(lambda x:1/np.sqrt(x**-3-1),0,1)[0];c=np.sqrt(1.5)*I
print('I',I,'T coeff',c)
rho,dp,R0=1000.,1.013e5,1e-3
T=c*R0*np.sqrt(rho/dp);print('T',T,'Rdot at R0/10',np.sqrt(2*dp/(3*rho)*(1e3-1)))
# integrate R R'' + 1.5 R'^2 = -dp/rho in dimensionless form: R in R0, t in T0=R0 sqrt(rho/dp)
def rhs(t,y):R,V=y;return [V,(-1-1.5*V**2)/R]
ev=lambda t,y:y[0]-1e-3;ev.terminal=True
s=solve_ivp(rhs,[0,2],[1,0],events=ev,rtol=1e-10,atol=1e-12,dense_output=True)
print('numerical t at R=1e-3',s.t_events[0],'vs analytic T_coll/T0',c)
tt=np.linspace(0,s.t[-1],400);Y=s.sol(tt)
# analytic R(t) by inverting t(R)=sqrt(3/2)*int_R^1 dx/sqrt(x^-3-1)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(tt/c,Y[0],'k-');ax[0].set_xlabel(r'$t/t_c$');ax[0].set_ylabel('$R/R_0$')
Rg=np.logspace(-3,0,200);Vg=np.sqrt(2/3*(Rg**-3-1))
ax[1].loglog(Rg,Vg,'k-',label=r'exact: $\sqrt{(2/3)(R_0^3/R^3-1)}$');ax[1].loglog(Rg,np.sqrt(2/3)*Rg**-1.5,'r--',label=r'slope $-3/2$')
ax[1].set_xlabel('$R/R_0$');ax[1].set_ylabel(r'$|\dot R|/\sqrt{\Delta p/\rho}$');ax[1].legend()
fig.tight_layout();fs.save(fig,'ch25_more4_bubble',params=dict(rho=rho,dp=dp,R0=R0))
