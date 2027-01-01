"""ch28 compressible-flow figures: isentropic ratios, nozzle, normal shock, theta-beta-M, Prandtl-Meyer, Fanno/Rayleigh."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.optimize import brentq
g=1.4
AR=lambda M:(1/M)*((2/(g+1))*(1+(g-1)/2*M**2))**((g+1)/(2*(g-1)))
T0T=lambda M:1/(1+(g-1)/2*M**2)
# (a) isentropic ratios and A/A*
M=np.linspace(0.02,4,400)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(M,T0T(M),'k-',label=r'$T/T_0$');ax[0].plot(M,T0T(M)**(g/(g-1)),'r--',label=r'$p/p_0$');ax[0].plot(M,T0T(M)**(1/(g-1)),'b-.',label=r'$\rho/\rho_0$')
ax[0].axvline(0.3,color='g',ls=':');ax[0].text(0.36,0.05,r'$\mathrm{Ma}=0.3$',color='g',fontsize=8)
ax[0].set_xlabel(r'Mach number $\mathrm{Ma}$');ax[0].set_ylabel('ratio to stagnation value');ax[0].legend()
Ms=np.linspace(0.05,1,200);Mp=np.linspace(1,4,300)
ax[1].plot(Ms,AR(Ms),'b-',label='subsonic');ax[1].plot(Mp,AR(Mp),'r--',label='supersonic');ax[1].set_ylim(0.9,6)
ax[1].set_xlabel(r'Mach number $\mathrm{Ma}$');ax[1].set_ylabel(r'$A/A^*$');ax[1].legend();ax[1].plot([1],[1],'ko')
fs.save(fig,'ch28_isentropic',params=dict(gamma=g))
# (b) nozzle pressure distributions
x=np.linspace(-1,1,400);A=1+0.8*x**2  # A*=1 at throat x=0, exit A/A*=1.8
Msub=np.array([brentq(lambda m:AR(m)-a,1e-3,1) for a in A]);Msup=np.array([brentq(lambda m:AR(m)-a,1,10) for a in A])
pr=lambda m:T0T(m)**(g/(g-1))
fig,ax=plt.subplots(figsize=(5.4,3.4))
xl=x<=0
ax.plot(x,pr(Msub),'b-',label='subsonic after throat (throat just sonic)')
ax.plot(x[xl],pr(Msup[xl])*np.nan,'k')
ps=np.where(xl,pr(Msub),pr(Msup));ax.plot(x,ps,'k-',label='design: supersonic isentropic')
# shock at A/A*=1.5 => x_s
xs=np.sqrt((1.5-1)/0.8);Ms1=brentq(lambda m:AR(m)-1.5,1,10)
p2=(1+2*g/(g+1)*(Ms1**2-1));M2=np.sqrt((1+(g-1)/2*Ms1**2)/(g*Ms1**2-(g-1)/2))
p01=pr(Ms1);p02=p01*p2*((1+0.2*M2**2)/(1+.2*Ms1**2))**3.5/p01*1  # p02/p01 below
p02r=p2*((1+(g-1)/2*M2**2)/(1+(g-1)/2*Ms1**2))**(g/(g-1))
As2=1.5/ (1.0) ; Astar2=1.5/AR(M2)  # new critical area
xr=x[x>=xs];Mr=np.array([brentq(lambda m:AR(m)-a/Astar2,1e-3,1) for a in A[x>=xs]])
ax.plot(x[x<xs],ps[x<xs],'r--',label='normal shock at $A/A^*=1.5$');ax.plot(xr,p02r*pr(Mr),'r--')
ax.plot([xs,xs],[pr(Ms1),p02r*pr(Mr[0])],'r--')
ax.set_xlabel(r'axial position $x/L$ (throat at 0, exit $A/A^*=1.8$)');ax.set_ylabel(r'$p/p_0$');ax.legend(fontsize=7,loc='lower left')
fs.save(fig,'ch28_nozzle',params=dict(gamma=g,Aexit=1.8,shock_AR=1.5))
print('exit design Ma',Msup[-1],'p/p0',pr(Msup[-1]),'p-exit with shock',p02r*pr(Mr[-1]),'sub exit',pr(Msub[-1]))
# (c) normal shock
M1=np.linspace(1,5,300);p=1+2*g/(g+1)*(M1**2-1);r=(g+1)*M1**2/((g-1)*M1**2+2);T=p/r
M2=np.sqrt((1+(g-1)/2*M1**2)/(g*M1**2-(g-1)/2));p0r=p*((1+(g-1)/2*M2**2)/(1+(g-1)/2*M1**2))**(g/(g-1))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(M1,p,'k-',label=r'$p_2/p_1$');ax[0].plot(M1,T,'r--',label=r'$T_2/T_1$');ax[0].plot(M1,r,'b-.',label=r'$\rho_2/\rho_1$');ax[0].axhline((g+1)/(g-1),color='b',ls=':',lw=.8)
ax[0].set_xlabel(r'upstream Mach number $\mathrm{Ma}_1$');ax[0].set_ylabel('jump ratio');ax[0].legend();ax[0].set_ylim(0,30)
ax[1].plot(M1,M2,'k-',label=r'$\mathrm{Ma}_2$');ax[1].plot(M1,p0r,'r--',label=r'$p_{02}/p_{01}$');ax[1].set_xlabel(r'upstream Mach number $\mathrm{Ma}_1$');ax[1].set_ylabel('downstream Mach, total-pressure ratio');ax[1].legend();ax[1].set_ylim(0,1.05)
fs.save(fig,'ch28_normalshock',params=dict(gamma=g))
# (d) theta-beta-M
fig,ax=plt.subplots(figsize=(5.2,3.4))
for Mv,c,ls in zip([1.5,2,3,5],'krbm',LS):
    b=np.radians(np.linspace(np.degrees(np.arcsin(1/Mv))+0.01,90,600))
    th=np.arctan(2/np.tan(b)*(Mv**2*np.sin(b)**2-1)/(Mv**2*(g+np.cos(2*b))+2))
    ax.plot(np.degrees(th),np.degrees(b),c=c,ls=ls,label=r'$\mathrm{Ma}_1=%g$'%Mv)
ax.plot([10],[39.31],'ko',ms=4);ax.plot([10],[83.70],'ko',ms=4,mfc='none')
ax.set_xlabel(r'deflection angle $\theta$ (deg)');ax.set_ylabel(r'shock angle $\beta$ (deg)');ax.legend(loc='lower right');ax.set_xlim(0,48)
fs.save(fig,'ch28_thetabeta',params=dict(gamma=g))
# (e) Prandtl-Meyer
nu=lambda m:np.sqrt((g+1)/(g-1))*np.arctan(np.sqrt((g-1)/(g+1)*(m**2-1)))-np.arctan(np.sqrt(m**2-1))
fig,ax=plt.subplots(figsize=(4.8,3.2));Mv=np.linspace(1,12,400)
ax.plot(Mv,np.degrees(nu(Mv)),'k-',label=r'$\nu(\mathrm{Ma})$');ax.plot(Mv,np.degrees(np.arcsin(1/Mv)),'r--',label=r'Mach angle $\mu$')
ax.axhline(130.45,color='b',ls=':');ax.text(6,134,r'$\nu_\max=130.45^\circ$',color='b',fontsize=8)
ax.plot([2,2.385],[26.38,36.38],'ko',ms=4);ax.set_xlabel(r'Mach number $\mathrm{Ma}$');ax.set_ylabel('angle (deg)');ax.legend(loc='center right');ax.set_ylim(0,145)
fs.save(fig,'ch28_pm',params=dict(gamma=g))
# (f) Fanno and Rayleigh in T/T*-s plane
Ma=np.concatenate([np.linspace(0.05,0.99,400),np.linspace(1.0,6,400)])
Tf=(g+1)/(2+(g-1)*Ma**2)                      # T/T* Fanno
# entropy relative to sonic state: s-s*=cv ln[(T/T*)(rho*/rho)^(g-1)] ; Fanno: rho u const, T0 const
cv=1/(g-1)
rhoF=1/(Ma*np.sqrt(Tf)) # rho/rho* since rho u = const, u/u*=Ma sqrt(T/T*)
sF=cv*np.log(Tf*rhoF**(-(g-1)))
pR=(g+1)/(1+g*Ma**2);TR=Ma**2*pR**2;rhoR=1/(Ma**2*pR) * 1  # rho/rho* = (1+g M^2)/((g+1)M^2)
rhoR=(1+g*Ma**2)/((g+1)*Ma**2);sR=cv*np.log(TR*rhoR**(-(g-1)))
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.plot(sF,Tf,'k-',label='Fanno (friction)');ax.plot(sR,TR,'r--',label='Rayleigh (heating)')
ax.plot([0],[1],'ko');ax.text(-0.02,1.03,r'sonic',fontsize=8,ha='right')
ax.set_xlabel(r'$(s-s^*)/R$');ax.set_ylabel(r'$T/T^*$');ax.legend(loc='upper left');ax.set_ylim(0,1.6);ax.set_xlim(-1.6,0.1)
fs.save(fig,'ch28_fanno_rayleigh',params=dict(gamma=g))
