import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
G,R,a0,nu=0.01,0.03,3e-3,1e-6
a=lambda t:np.sqrt(a0**2+4*nu*t);Uf=lambda t:G/(4*np.pi*R)*(np.log(8*R/a(t))-0.25);Ef=lambda t:0.5*G**2*R*(np.log(8*R/a(t))-1.75)
t=np.linspace(0,30,601)
dist=np.concatenate([[0],np.cumsum(0.5*(Uf(t[1:])+Uf(t[:-1]))*np.diff(t))])
print('U0',Uf(0),'E0/rho',Ef(0),'I/rho',np.pi*G*R**2,'U30',Uf(30),'a30',a(30),'dist30',dist[-1],'E30/E0',Ef(30)/Ef(0),'a/R30',a(30)/R,'Re',G/nu)
# check dissipation
tt=10.;h=1e-3;print('dE/dt',(Ef(tt+h)-Ef(tt-h))/(2*h),'-nu G^2 R/a^2',-nu*G**2*R/a(tt)**2)
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
ax[0].plot(t,Uf(t)*100,'k-',label=r'speed $U$ (cm/s)');ax[0].plot(t,a(t)/R*10,'r--',label=r'$10\,a/R$');ax[0].plot(t,Ef(t)/Ef(0),'b-.',label=r'$E/E_0$');ax[0].set_xlabel('$t$ (s)');ax[0].legend()
ax[1].plot(t,dist*100,'k-');ax[1].set_xlabel('$t$ (s)');ax[1].set_ylabel('distance travelled (cm)')
fig.tight_layout()
fs.save(fig,'ch25_more3_ring',params=dict(G=G,R=R,a0=a0,nu=nu))
