"""Thermal wind: geostrophic wind from a hydrostatic ideal-gas atmosphere with a meridional temperature gradient; check against the formula."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
g=9.81; R=287.; Om=7.292e-5
def setup(G=1e-5,Gam=6e-3,Ts0=288.,lat=45.):
    f=2*Om*np.sin(np.radians(lat))
    Ts=lambda y: Ts0-G*y
    lnp=lambda y,z: (g/(R*Gam))*np.log((Ts(y)-Gam*z)/Ts(y))      # ln(p/p00), p uniform on z=0
    def ug(y,z,dy=1e3): return -(R*(Ts(y)-Gam*z)/f)*(lnp(y+dy,z)-lnp(y-dy,z))/(2*dy)
    return f,Ts,ug
if __name__=='__main__':
    f,Ts,ug=setup(); z=np.linspace(0,12e3,121)
    print('f',f,'simple shear -(g/(fT))dT/dy at T=250 K:',-(g/(f*250))*(-1e-5)*1e3,'m/s per km (with dT/dy=-1e-5 K/m)')
    for zz in (5e3,10e3): print('u_g at',zz,ug(0.,zz))
    sh=(ug(0,10e3)-ug(0,9e3))/1e3; T10=Ts(0)-6e-3*9.5e3; print('numerical shear near 10 km',sh*1e3,'m/s/km; formula',(g/(f*T10))*1e-5*1e3,' + extra (u/T)dT/dz',ug(0,9.5e3)/T10*(-6e-3)*1e3)
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
    for G,c,ls in ((0.5e-5,'k','-'),(1e-5,'r','--'),(2e-5,'b','-.')):
        f,Ts,ug=setup(G=G); ax[0].plot([ug(0.,zz) for zz in z],z/1e3,c+ls,label=r'$|\partial_yT|=%.1f$ K per 100 km'%(G*1e5)); print('G',G,'u(10km)',ug(0.,10e3))
    ax[0].set_xlabel(r'geostrophic wind $u_g$ (m/s)'); ax[0].set_ylabel(r'height $z$ (km)'); ax[0].legend(fontsize=8,loc='lower right')
    lat=np.linspace(5,80,200); fl=2*Om*np.sin(np.radians(lat)); T=250.
    ax[1].semilogy(lat,(g/(fl*T))*1e-5*1e3,'k-'); ax[1].set_xlabel(r'latitude $\varphi$ (degrees)'); ax[1].set_ylabel(r'shear $\partial u_g/\partial z$ (m s$^{-1}$ per km)')
    ax[1].text(25,25,r'diverges as $f\to0$ at the equator',fontsize=8,color='0.3')
    ax[0].text(.03,.92,'(a)',transform=ax[0].transAxes); ax[1].text(.85,.85,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch28_more4_thermalwind',params=dict(lapse=6e-3,Ts0=288,lat=45))
