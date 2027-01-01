import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rho,d,U=1000.,0.05,12.;A=np.pi*d**2/4
print('A',A,'Q',A*U,'mdot',rho*A*U,'F plate',rho*A*U**2,'KE flux',0.5*rho*A*U**3,'Pmax single',4/27*rho*A*U**3,'Pelton',0.5*rho*A*U**3)
v=np.linspace(0,1,201)
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(v,2*v*(1-v)**2,'k-',label='single moving flat plate');ax.plot(v,2*v*(1-v),'r--',label='series of flat plates')
ax.plot(v,4*v*(1-v),'b-.',label=r'series of $180^\circ$ vanes')
ax.set_xlabel(r'$V/U$');ax.set_ylabel(r'$P/(\frac{1}{2}\rho AU^3)$');ax.legend();ax.set_ylim(0,1.05)
fig.tight_layout()
fs.save(fig,'ch24_more3_jet',params=dict(rho=rho,d=d,U=U))
