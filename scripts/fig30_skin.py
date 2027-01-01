import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import brentq
Re=np.logspace(3,8,300)
# pipe (Darcy lambda)
lam_pr=np.array([brentq(lambda l:1/np.sqrt(l)-2*np.log10(r*np.sqrt(l))+0.8,1e-4,0.2) for r in Re])
fig,ax=plt.subplots(1,2,figsize=(9,3.5))
a=ax[0]; m=Re<2.3e3; a.loglog(Re[m],64/Re[m],'k-',label=r'laminar $64/Re_D$')
a.loglog(Re[Re>3e3],lam_pr[Re>3e3],'r--',label='Prandtl')
m=(Re>3e3)&(Re<1e5); a.loglog(Re[m],0.3164*Re[m]**-0.25,'b-.',label='Blasius')
a.set_xlim(1e3,1e8);a.set_ylim(0.007,0.1);a.set_xlabel(r'$Re_D=U_bD/\nu$');a.set_ylabel(r'Darcy friction factor $\lambda$');a.legend()
b=ax[1]; Rl=np.logspace(5,9.5,300)
cf_s=np.array([brentq(lambda c:0.242/np.sqrt(c)-np.log10(r*c),1e-5,1e-1) for r in Rl])
m=Rl<5e6; b.loglog(Rl[m],1.328/np.sqrt(Rl[m]),'k-',label=r'laminar (Blasius)')
b.loglog(Rl[Rl>5e5],0.074*Rl[Rl>5e5]**-0.2,'b-.',label=r'$0.074\,Re_L^{-1/5}$')
b.loglog(Rl[Rl>5e5],cf_s[Rl>5e5],'r--',label=r'K\'arm\'an--Schoenherr')
b.set_xlabel(r'$Re_L=U_\infty L/\nu$');b.set_ylabel(r'mean $\bar C_f$ of a flat plate');b.legend();b.set_ylim(1.5e-3,6e-3);b.set_xlim(1e5,3e9)
fs.save(fig,'ch30_skin_friction',params=dict(pipe='Prandtl universal law',plate='Karman-Schoenherr'))
for r in (1e4,1e5,1e6,1e7):
    l=brentq(lambda l:1/np.sqrt(l)-2*np.log10(r*np.sqrt(l))+0.8,1e-4,0.2); print('pipe',r,l,0.3164*r**-0.25)
for r in (1e6,1e7,1e8,1e9):
    print('plate',r,brentq(lambda c:0.242/np.sqrt(c)-np.log10(r*c),1e-5,1e-1),0.074*r**-0.2)
# ---- drag reduction / MDR ----
Re=np.logspace(3.3,6,200)
fig,ax=plt.subplots(1,2,figsize=(9,3.5))
f_n=np.array([brentq(lambda f:1/np.sqrt(f)-4*np.log10(r*np.sqrt(f))+0.4,1e-5,0.1) for r in Re])
f_v=np.array([brentq(lambda f:1/np.sqrt(f)-19*np.log10(r*np.sqrt(f))+32.4,1e-6,0.1) for r in Re])
a=ax[0]; a.loglog(Re,16/Re,'k:',label=r'laminar $16/Re$'); a.loglog(Re,f_n,'k-',label='Newtonian (Prandtl)'); a.loglog(Re,f_v,'r--',label='Virk MDR')
a.set_xlabel(r'$Re_D$');a.set_ylabel(r'Fanning friction factor $f=2\tau_w/\rho U_b^2$');a.legend();a.set_ylim(8e-4,1e-2)
for r in (1e4,1e5):
    fn=brentq(lambda f:1/np.sqrt(f)-4*np.log10(r*np.sqrt(f))+0.4,1e-5,.1); fv=brentq(lambda f:1/np.sqrt(f)-19*np.log10(r*np.sqrt(f))+32.4,1e-6,.1); print('DR at Re',r,fn,fv,1-fv/fn)
y=np.logspace(0,3.3,300); kap=0.41
from scipy.special import lambertw
def musker(y): return 5.424*np.arctan((2*y-8.15)/16.7)+np.log10((y+10.6)**9.6/(y**2-8.15*y+86)**2)-3.52
b=ax[1]; b.semilogx(y,musker(y),'k-',label='Newtonian')
Um=musker(y); ye=40; 
dr=np.where(y<11.6,y,np.where(y<ye,11.7*np.log(y)-17.0,11.7*np.log(ye)-17.0+np.log(y/ye)/kap))
b.semilogx(y,np.where(y<11.6,y,np.where(y<ye,np.maximum(11.7*np.log(y)-17.0,Um),dr)),'b-.',label=r'polymer, thickened buffer')
b.semilogx(y[y>=11.6],11.7*np.log(y[y>=11.6])-17.0,'r--',label=r'MDR: $11.7\ln y^+-17.0$')
b.semilogx(y,np.log(y)/kap+5,'k:',lw=0.8); b.set_ylim(0,60);b.set_xlim(1,1500);b.set_xlabel(r'$y^+$');b.set_ylabel(r'$U^+$');b.legend(loc='upper left')
fs.save(fig,'ch30_drag_reduction',params=dict(virk='1/sqrt(f)=19log10(Re sqrt f)-32.4',elastic_sublayer='11.7 ln y+ - 17.0'))
# ---- roughness ----
fig,ax=plt.subplots(1,2,figsize=(9,3.5))
ks=np.logspace(-0.5,3.5,200); dU=np.log(1+0.238*ks)/kap
ax[1].semilogx(ks,dU,'k-',label=r'$\kappa^{-1}\ln(1+0.238\,k_s^+)$'); ax[1].semilogx(ks[ks>20],np.log(ks[ks>20])/kap-3.5,'r--',label=r'fully rough: $\kappa^{-1}\ln k_s^+-3.5$')
ax[1].set_xlabel(r'$k_s^+=k_su_\tau/\nu$');ax[1].set_ylabel(r'$\Delta U^+$');ax[1].legend(loc='upper left');ax[1].set_ylim(0,20)
y=np.logspace(0,4,300)
ax[0].semilogx(y,np.log(y)/kap+5,'k-',label='smooth')
for k,ls,c in [(100,'--','r'),(1000,'-.','b')]:
    dUk=np.log(1+0.238*k)/kap; m=y>1.5*k; ax[0].semilogx(y[m],(np.log(y)/kap+5-dUk)[m],ls=ls,color=c,label=r'rough, $k_s^+=%d$ ($\Delta U^+=%.1f$)'%(k,dUk))
ax[0].set_ylim(0,30);ax[0].set_xlim(1,1e4);ax[0].set_xlabel(r'$y^+$');ax[0].set_ylabel(r'$U^+$');ax[0].legend(loc='upper left')
fs.save(fig,'ch30_roughness',params=dict(kappa=kap,B=5.0,B_rough=8.5))
for k in (10,100,1000): print('dU',k,np.log(1+0.238*k)/kap, np.log(k)/kap-3.5)
