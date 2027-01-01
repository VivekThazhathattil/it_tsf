import numpy as np, matplotlib.pyplot as plt, figstyle
from scipy import integrate
# potential flow past a sphere (radius a=1, U=1): u_r=U cos t (1-a^3/r^3), u_t=-U sin t (1+a^3/(2 r^3))
def Sij2(r,t):
    # S:S in spherical coords for axisymmetric flow via finite diff of the exact field
    h=1e-5
    ur=lambda r,t: np.cos(t)*(1-1/r**3); ut=lambda r,t: -np.sin(t)*(1+0.5/r**3)
    drur=(ur(r+h,t)-ur(r-h,t))/(2*h); drut=(ut(r+h,t)-ut(r-h,t))/(2*h)
    dtur=(ur(r,t+h)-ur(r,t-h))/(2*h); dtut=(ut(r,t+h)-ut(r,t-h))/(2*h)
    err=drur; ett=dtut/r+ur(r,t)/r; epp=ur(r,t)/r+ut(r,t)*np.cos(t)/(r*np.sin(t))
    ert=0.5*(r*drut-ut(r,t)/r+dtur/r) if False else 0.5*(drut-ut(r,t)/r+dtur/r)
    return err**2+ett**2+epp**2+2*ert**2
f=lambda t,r: 2*np.pi*r**2*np.sin(t)*Sij2(r,t)
D,_=integrate.dblquad(f,1,200,0,np.pi,epsabs=1e-8,epsrel=1e-8)  # inner var t
Phi=2*D  # dissipation / mu with eps=2 nu S:S -> Phi = 2 mu * int S:S
print('2*int S:S dV =',Phi,' 12*pi=',12*np.pi)
th=np.linspace(0,np.pi,181); r=np.linspace(1,4,200)
fig,ax=plt.subplots(1,2,figsize=(7.2,3.1))
R,T=np.meshgrid(np.linspace(1,5,300),np.linspace(0,np.pi,300)); 
X,Y=R*np.cos(T),R*np.sin(T); psi=0.5*R**2*np.sin(T)**2*(1-1/R**3)
ax[0].contour(np.concatenate([X,X]),np.concatenate([Y,-Y]),np.concatenate([psi,psi]),levels=np.linspace(0.02,1.5,12),colors='k',linewidths=0.8)
ax[0].fill(np.cos(np.linspace(0,2*np.pi,100)),np.sin(np.linspace(0,2*np.pi,100)),color='0.8',ec='k')
ax[0].set_aspect('equal'); ax[0].set_xlim(-3,3); ax[0].set_ylim(-3,3); ax[0].set_xlabel('$x/a$'); ax[0].set_ylabel('$y/a$')
ax[1].plot(np.degrees(th),1.5*np.sin(th),'k-',label='potential flow, $|u_\\theta|/U$')
ax[1].plot(np.degrees(th),0*th,'r--',label='no-slip wall')
ax[1].set_xlabel('angle from the front stagnation point $\\theta$ (deg)'); ax[1].set_ylabel('wall-tangential speed $/U$'); ax[1].legend(loc='lower center')
ax[1].set_xticks([0,45,90,135,180])
fig.tight_layout(); figstyle.save(fig,'ch24_more2_irrot',params=dict(Phi_over_mu=float(Phi)))
