import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rho,nu,U,L,S=1025.,1.19e-6,8.,120.,2500.
ReL=U*L/nu;print('ReL',ReL)
cft=lambda R:0.074*R**-0.2;cfs=lambda R:0.455/np.log10(R)**2.58;cfc=lambda R:0.074*R**-0.2-1700/R
for n,f in [('1/5',cft),('Schlichting',cfs),('composite',cfc)]: print(n,f(ReL),'D kN',0.5*rho*U**2*S*f(ReL)/1e3)
x=np.linspace(1,L,400);Rx=U*x/nu;dl=0.37*x*Rx**-0.2;ds=dl/8;th=7/72*dl
print('delta(L)',dl[-1],'delta*',ds[-1],'theta',th[-1],'cf(L)',0.0592*ReL**-0.2/ 1.0 *1,'Retau est',U*0.0592**0.5*0)
cfx=0.0592*Rx**-0.2;print('cf local at L',cfx[-1],'utau',U*np.sqrt(cfx[-1]/2),'delta+',dl[-1]*U*np.sqrt(cfx[-1]/2)/nu)
D=0.5*rho*U**2*S*cfs(ReL);print('P MW',D*U/1e6,'x_tr',5e5*nu/U)
# model scale
Lm=4.;Um=2.;Rm=Um*Lm/1.14e-6;print('model Re',Rm,'xtr fraction',5e5/Rm,'cft',cft(Rm),'cfc',cfc(Rm))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(x,dl,'k-',label=r'$\delta$');ax[0].plot(x,ds,'r--',label=r'$\delta^*$');ax[0].plot(x,th,'b-.',label=r'$\theta$');ax[0].set_xlabel('distance from bow $x$ (m)');ax[0].set_ylabel('thickness (m)');ax[0].legend()
R=np.logspace(5,10,200);ax[1].semilogx(R,cft(R)*1e3,'k-',label=r'turbulent $0.074\,\mathrm{Re}^{-1/5}$');ax[1].plot(R,0.455/np.log10(R)**2.58*1e3,'r--',label='Schlichting log fit')
ax[1].plot(R,cfc(R)*1e3,'b-.',label='transition at $5\\times10^5$');ax[1].plot(R,1.328*R**-0.5*1e3,'c:',label='laminar')
ax[1].set_ylim(0,8);ax[1].set_xlabel(r'$\mathrm{Re}_L$');ax[1].set_ylabel(r'$10^3\,C_F$');ax[1].legend(fontsize=7);ax[1].plot([ReL],[cfs(ReL)*1e3],'ms')
fig.tight_layout()
fs.save(fig,'ch26_more3_hull',params=dict(U=U,L=L,nu=nu))
