"""Exam problem: wind-driven subtropical gyre, Sverdrup balance and Stommel western boundary layer (sin-curl wind)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
Om=7.292e-5; a=6.371e6; phi=np.radians(30); f=2*Om*np.sin(phi); beta=2*Om*np.cos(phi)/a
rho=1025.; tau0=0.1; Lx=5e6; Ly=3e6; r=1e-6; Ah=500.; Av=1e-2; H=1000.; U=0.05
gam=np.pi/Ly; C=tau0*gam/rho
if __name__=='__main__':
    print('f',f,'beta',beta,'Ro',U/(f*Ly),'f*Ly',f*Ly)
    curl=tau0*gam; print('curl',curl,'Ekman pumping m/yr',curl/(rho*f)*3.156e7,'Sverdrup transport m2/s',curl/(rho*beta),'Sv',curl/(rho*beta)*Lx/1e6)
    print('DE',np.sqrt(2*Av/f),'Ev',Av/(f*H**2),'Eh',Ah/(f*Ly**2),'deltaM km',(Ah/beta)**(1/3)/1e3,'deltaS km',r/beta/1e3)
    # Stommel: r f'' + beta f' - r gam^2 f = -C  (beta*psi_x = curl/rho - r*lap psi), f(0)=f(Lx)=0
    D=np.sqrt(beta**2+4*r**2*gam**2); m1=(-beta+D)/(2*r); m2=(-beta-D)/(2*r); fp=C/(r*gam**2)
    A=np.array([[1,1],[np.exp(m1*Lx),np.exp(m2*Lx)]]); c=np.linalg.solve(A,[-fp,-fp])
    fx=lambda x: fp+c[0]*np.exp(m1*x)+c[1]*np.exp(m2*x)
    x=np.linspace(0,Lx,1001); F=fx(x); print('boundary layer km',-1e-3/m2,'psimax Sv',F.max()/1e6,'x at max km',x[np.argmax(F)]/1e3,'sverdrup interior psi at x=Lx/2', (curl/(rho*beta))*Lx/2/1e6)
    fig,ax=plt.subplots(1,2,figsize=(8.8,3.6))
    y=np.linspace(0,Ly,121); X,Y=np.meshgrid(x[::10],y); P=np.outer(np.sin(gam*y),F[::10])/1e6
    cs=ax[0].contour(X/1e6,Y/1e6,P,levels=np.arange(5,60,5),colors='k',linewidths=0.8)
    ax[0].set_xlabel(r'$x$ (1000 km)'); ax[0].set_ylabel(r'$y$ (1000 km)')
    # v at mid-latitude (south direction negative): v = psi_x
    v=np.gradient(F,x); ax[1].plot(x/1e3,v/H*100,'k-',label='Stommel (mean over depth $H$)')
    ax[1].plot(x/1e3,-C/beta*np.ones_like(x)*(Lx-x)*0-(C/beta)*np.ones_like(x)/H*100,'r--',label='Sverdrup interior')
    ax[1].set_xlabel(r'$x$ (km)'); ax[1].set_ylabel(r'$\bar v$ at $y=L_y/2$ (cm/s)'); ax[1].legend(fontsize=8)
    ax[1].set_xlim(0,1500)
    print('v max boundary cm/s',v.max()/H*100,'interior cm/s',-C/beta/H*100,'transport boundary Sv',F.max()/1e6)
    fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch28_more3_gyre',params=dict(tau0=tau0,Lx=Lx,Ly=Ly,r=r,lat=30))
