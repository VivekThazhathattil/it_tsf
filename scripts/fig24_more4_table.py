import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.integrate import quad
# normalised by bulk speed Ub, gap h (planes) or diameter h (pipe); s = distance from wall / h
cou=lambda s:2*s;pp=lambda s:6*s*(1-s);pipe=lambda s:2*(1-(1-2*s)**2)   # s=wall distance/D, r/R=1-2s
for n,f,w in [('Couette',cou,1),('Poiseuille',pp,1),('pipe',pipe,None)]:
    if n=='pipe':
        Ub=quad(lambda s:f(s)*2*(1-2*s)*2,0,.5)[0]   # area avg: (2/R^2)∫u r dr, r/R=1-2s, dr=-R*2ds
        um=2;g2=quad(lambda s:(8*(1-2*s)*0+ (4*(1-2*s)*2)**2) *2*(1-2*s)*2,0,.5)[0]
    else:
        Ub=quad(f,0,1)[0];um=max(f(np.linspace(0,1,1001)));h=1e-6
        g2=quad(lambda s:((f(s+h)-f(s-h))/(2*h))**2,0.0005,0.9995)[0]
    print(n,'Ub',Ub,'umax',um,'<gamma^2>',g2)
s=np.linspace(0,1,201);sp=np.linspace(0,.5,201)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(s,cou(s),'k-',label='Couette');ax[0].plot(s,pp(s),'r--',label='plane Poiseuille');ax[0].plot(sp,pipe(sp),'b-.',label='pipe')
ax[1].plot(s,2+0*s,'k-');ax[1].plot(s,np.abs(6*(1-2*s)),'r--');ax[1].plot(sp,8*(1-2*sp),'b-.')
ax[0].set_xlabel(r'distance from wall / ($h$ or $D$)');ax[0].set_ylabel(r'$u/U_b$');ax[0].legend(fontsize=8)
ax[1].set_xlabel(r'distance from wall / ($h$ or $D$)');ax[1].set_ylabel(r'$|\mathrm{d}u/\mathrm{d}y|\,(h\ \mathrm{or}\ D)/U_b$')
fig.tight_layout();fs.save(fig,'ch24_more4_table')
