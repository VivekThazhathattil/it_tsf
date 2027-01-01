import numpy as np, matplotlib.pyplot as plt, figstyle
g=9.80665; R=287.05; cp=1004.7; T0=288.15; p0=101325.; L=0.0065
z=np.linspace(0,20e3,400)
T=np.where(z<11e3,T0-L*z,T0-L*11e3); p11=p0*((T0-L*11e3)/T0)**(g/(R*L))
p=np.where(z<11e3,p0*(T/T0)**(g/(R*L)),p11*np.exp(-g*(z-11e3)/(R*T)))
dTdz=np.where(z<11e3,-L,0.); N2=g/T*(dTdz+g/cp); N=np.sqrt(N2)
print('p11',p11,'N trop',N[0],'N strat',N[-1],'period trop min',2*np.pi/N[0]/60,'H',R*288.15/g)
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
ax[0].semilogx(p/100,z/1e3,'k-',label='standard atmosphere')
ax[0].semilogx(p0*np.exp(-g*z/(R*T0))/100,z/1e3,'r--',label='isothermal, $H=8.4$ km')
ax[0].set_xlabel('pressure $p$ (hPa)'); ax[0].set_ylabel('height $z$ (km)'); ax[0].legend(loc='upper right')
ax[1].plot(N,z/1e3,'k-'); ax[1].set_xlabel('buoyancy frequency $N$ (s$^{-1}$)'); ax[1].set_ylabel('height $z$ (km)')
ax[1].set_xlim(0,0.025)
fig.tight_layout(); figstyle.save(fig,'ch24_more2_atmos',params=dict(g=g,R=R,cp=cp,L=L))
