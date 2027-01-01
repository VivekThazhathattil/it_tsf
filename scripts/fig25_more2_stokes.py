import numpy as np, matplotlib.pyplot as plt, figstyle
from scipy.integrate import solve_ivp
g=9.81;T=12.;a=1.0;w=2*np.pi/T;k=w**2/g
def rhs(t,s,k=k,w=w,a=a):
    x,z=s; e=a*w*np.exp(k*z); ph=k*x-w*t; return [e*np.cos(ph),e*np.sin(ph)]
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
tt=np.linspace(0,6*T,3000)
for z0,ls,c in [(0,'-','k'),(-5,'--','r'),(-15,'-.','b')]:
    zs=z0+a*np.exp(k*z0)
    s=solve_ivp(rhs,[0,6*T],[0,zs],t_eval=tt,rtol=1e-10,atol=1e-10)
    ax[0].plot(s.y[0],s.y[1],ls=ls,color=c,label=f'mean depth $\\bar z={z0}$ m')
    drift=(s.y[0][-1]-s.y[0][0])/(6*T); print(z0,'numeric drift',drift,'theory',w*k*a**2*np.exp(2*k*z0),'mean z',s.y[1].mean())
ax[0].set_xlabel('$x$ (m)'); ax[0].set_ylabel('$z$ (m)'); ax[0].set_ylim(-23,1.5); ax[0].legend(fontsize=8,loc='lower center')
z=np.linspace(-40,0,200); 
ax[1].plot(100*w*k*a**2*np.exp(2*k*z),z,'k-',label='$T=12$ s, $a=1$ m'); 
w2=2*np.pi/6;k2=w2**2/g; ax[1].plot(100*w2*k2*0.5**2*np.exp(2*k2*z),z,'r--',label='$T=6$ s, $a=0.5$ m')
ax[1].set_xlabel('Stokes drift $\\bar u_S$ (cm/s)'); ax[1].set_ylabel('$z$ (m)'); ax[1].legend(fontsize=8,loc='lower right')
fig.subplots_adjust(wspace=0.35); figstyle.save(fig,'ch25_more2_stokes')
print('k',k,'drift surf cm/s',100*w*k*a**2,'km/day',w*k*a**2*86400/1e3,'1/2k',1/(2*k),'wind',w2*k2*0.25)
