"""Rotating frame: straight inertial path appears curved; equation r''=-2 Om x r' - Om x (Om x r) checked numerically; paraboloid free surface."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import solve_ivp
Om=1.0; g=9.81
def rot(v,th): c,s=np.cos(th),np.sin(th); return np.array([c*v[0]+s*v[1],-s*v[0]+c*v[1]])  # inertial -> frame rotating by +th
if __name__=='__main__':
    x0=np.array([-1.,0.6]); u=np.array([1.,0.]); t=np.linspace(0,2.2,400)
    xi=x0[:,None]+u[:,None]*t; xr=np.array([rot(xi[:,k],Om*t[k]) for k in range(len(t))]).T
    # velocity in rotating frame at t=0: u - Om x x0 ; integrate rotating-frame equation of motion
    vr0=u-Om*np.array([-x0[1],x0[0]])
    def f(tt,s): x,y,vx,vy=s; return [vx,vy,2*Om*vy+Om**2*x,-2*Om*vx+Om**2*y]  # -2 Om z x v - Om x(Om x r), Om along +z
    sol=solve_ivp(f,[0,2.2],[*x0,*vr0],t_eval=t,rtol=1e-11,atol=1e-12)
    err=np.abs(sol.y[:2]-xr).max(); print('max deviation rotating-frame ODE vs kinematic transform',err)
    # inertial oscillation: particle at rest relative to rotating frame, no centrifugal (balanced) -> use Coriolis only f=2Om
    fig,ax=plt.subplots(1,2,figsize=(9.8,4.0),gridspec_kw=dict(width_ratios=[1.25,1]))
    ax[0].plot(xi[0],xi[1],'k-',label='inertial frame (straight)'); ax[0].plot(xr[0],xr[1],'r--',label='rotating frame (curved)')
    ax[0].plot(sol.y[0],sol.y[1],'b:',lw=1.2,label=r'frame ODE with Coriolis + centrifugal')
    ax[0].plot(*x0,'ko',ms=4); ax[0].set_aspect('equal'); ax[0].set_xlabel(r'$x/L$'); ax[0].set_ylabel(r'$y/L$'); ax[0].legend(fontsize=6.5,loc='lower center'); ax[0].set_ylim(-3.3,1.2); ax[0].set_xlim(-1.8,1.7)
    r=np.linspace(0,0.1,100)
    for Omg,c,ls in ((5,'k','-'),(10,'r','--'),(15,'b','-.')): ax[1].plot(r*100,Omg**2*r**2/(2*g)*100,c+ls,label=r'$\Omega=%d$ rad/s'%Omg); print(Omg,'rim rise cm',Omg**2*0.1**2/(2*g)*100)
    ax[1].set_xlabel(r'radius $r$ (cm)'); ax[1].set_ylabel(r'surface height $z_s(r)-z_s(0)$ (cm)'); ax[1].legend(loc='upper left')
    ax[0].text(.03,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.06,.5,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch28_more4_rotframe',params=dict(Omega=Om,g=g,R=0.1))
    print('liquid mirror F=10 m: Omega',np.sqrt(g/(2*10)),'period',2*np.pi/np.sqrt(g/20))
