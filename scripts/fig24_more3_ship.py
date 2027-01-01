import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
g=9.81;Ls,Us,nus=150.,10.,1.19e-6;lam=25;Lm=Ls/lam;num=1.14e-6
Fr=Us/np.sqrt(g*Ls);Um=Fr*np.sqrt(g*Lm);Res=Us*Ls/nus;Rem=Um*Lm/num
cf=lambda R:0.075/(np.log10(R)-2)**2
print('Fr',Fr,'Um',Um,'Res',Res,'Rem',Rem,'CFs',cf(Res),'CFm',cf(Rem),'Uvisc',Res*num/Lm)
CTm=0.0042;CR=CTm-cf(Rem);CTs=cf(Res)+CR+0.0004;S=3200.;R=0.5*1025*S*Us**2*CTs
print('CR',CR,'CTs',CTs,'R kN',R/1e3,'P MW',R*Us/1e6,'Sm',S/lam**2)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
Rr=np.logspace(5,10,200);ax[0].semilogx(Rr,cf(Rr)*1e3,'k-',label='ITTC-57 line')
ax[0].plot(Rem,cf(Rem)*1e3,'ro',label='model');ax[0].plot(Res,cf(Res)*1e3,'bs',label='ship');ax[0].set_xlabel(r'$\mathrm{Re}_L=UL/\nu$');ax[0].set_ylabel(r'$10^3\,C_F$');ax[0].legend()
L=np.logspace(0,2.5,100)
ax[1].loglog(L,np.sqrt(g*L)*Fr,'k-',label=r'$\mathrm{Fr}=0.261$ (same wave pattern)')
ax[1].loglog(L,Res*nus/L*np.ones_like(L),'r--',label=r'$\mathrm{Re}=1.26\times10^9$ (same viscous scaling)')
ax[1].plot(Ls,Us,'bs');ax[1].plot(Lm,Um,'ro');ax[1].set_xlabel(r'length $L$ (m)');ax[1].set_ylabel(r'speed $U$ (m/s)');ax[1].legend(loc='lower right',fontsize=6)
fig.tight_layout()
fs.save(fig,'ch24_more3_ship',params=dict(Ls=Ls,Us=Us,lam=lam))
