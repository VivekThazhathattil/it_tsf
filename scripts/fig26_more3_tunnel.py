import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
a,L,U0,nu,rho=0.5,2.0,40.,1.5e-5,1.2
x=np.linspace(0.02,L,300);Uc=np.full_like(x,U0)
for it in range(60):
    ds=0.046*x*(Uc*x/nu)**-0.2;Uc=U0*(a/(a-2*ds))**2*0+U0*(a**2/(a-2*ds)**2)
ds=0.046*x*(Uc*x/nu)**-0.2;i=-1
print('delta*(L)',ds[i],'Uc/U0',Uc[i]/U0,'Uc',Uc[i],'Re',U0*L/nu,'delta',8*ds[i])
cp=1-(Uc/U0)**2;print('Cp end',cp[i],'dp Pa',-0.5*rho*(Uc[i]**2-U0**2))
ang=np.degrees(np.gradient(ds,x));print('wall angle deg at end',ang[i],'mean',np.degrees(ds[i]/L))
print('area frac',(a-2*ds[i])**2/a**2)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(x,ds*1e3,'k-');ax[0].set_xlabel('$x$ (m)');ax[0].set_ylabel(r'$\delta^*$ (mm)')
ax[1].plot(x,Uc,'r--',label='core speed (no compensation)');ax[1].plot(x,U0*np.ones_like(x),'k-',label='$U_0$ (nominal)')
ax[1].set_xlabel('$x$ (m)');ax[1].set_ylabel('$U$ (m/s)');ax[1].legend(fontsize=7)
fig.tight_layout()
fs.save(fig,'ch26_more3_tunnel',params=dict(a=a,L=L,U0=U0))
