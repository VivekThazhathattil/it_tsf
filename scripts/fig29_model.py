"""Pope model spectrum (re-tuned to be exactly consistent), f(r), g(r), 1D spectra and scale ratios for ch29."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import trapezoid as tz, cumulative_trapezoid as ct
from scipy.optimize import fsolve
C,p0,cL,beta,ceta=1.5,2.,6.78,5.2,0.40
k=np.logspace(-5,1.4,200000)
def Em(k,Lm,em):
    fL=(k*Lm/np.sqrt((k*Lm)**2+cL))**(5/3+p0); fe=np.exp(-beta*(((k*em)**4+ceta**4)**.25-ceta))
    return C*k**(-5/3)*fL*fe
def setup(Rl):  # nu=eps=1 so eta=1
    kt=np.sqrt(3*Rl**2/20)
    def eq(p):
        E=Em(k,np.exp(p[0]),np.exp(p[1])); return [tz(E,k)/kt-1,2*tz(k**2*E,k)-1]
    p=fsolve(eq,[np.log(kt**1.5),0.]); Lm,em=np.exp(p); return dict(Lm=Lm,em=em,kin=kt,E=Em(k,Lm,em),Rl=Rl,L=kt**1.5)
def oned(E):
    A=np.append(ct((E/k)[::-1],-k[::-1],initial=0)[::-1]*(-1),0)  # int_k^inf E/k
    A=-ct((E/k)[::-1],k[::-1],initial=0)[::-1]*(-1)
    B=-ct((E/k**3)[::-1],k[::-1],initial=0)[::-1]*(-1)
    A=ct((E/k)[::-1],-k[::-1],initial=0)[::-1]; B=ct((E/k**3)[::-1],-k[::-1],initial=0)[::-1]
    E11=A-k**2*B; E22=0.5*(E11-k*np.gradient(E11,k)); return E11,E22
Rls=[30,60,120,240,480]; fig,ax=plt.subplots(1,2,figsize=(9.4,3.5)); print('model consistency and parameters')
for i,Rl in enumerate(Rls):
    m=setup(Rl); print(Rl,'L_model/L',m['Lm']/m['L'],'eta_model',m['em'],'peak k eta of dissipation spectrum',k[np.argmax(k**2*m['E'])])
    ax[0].loglog(k,m['E'],color='krbcmg'[i],ls=fs.LS[i],label=r'$Re_\lambda=%d$'%Rl); ax[1].semilogx(k,k**2*m['E'],color='krbcmg'[i],ls=fs.LS[i])
kk=np.logspace(-3.3,-0.3,50); ax[0].loglog(kk,1.5*kk**(-5/3),color='0.5',lw=.8); ax[0].text(3e-3,3e4,r'$1.5\,(k\eta)^{-5/3}$',color='0.4')
ax[0].set_xlabel(r'$k\eta$');ax[0].set_ylabel(r'$E(k)/(\varepsilon\nu^5)^{1/4}$');ax[0].set_xlim(1e-4,3);ax[0].set_ylim(1e-5,1e8);ax[0].legend()
ax[1].set_xlabel(r'$k\eta$');ax[1].set_ylabel(r'$(k\eta)^2E(k)/(\varepsilon\nu^5)^{1/4}$');ax[1].set_xlim(1e-3,2)
ax[0].text(.03,.07,'(a)',transform=ax[0].transAxes);ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
fs.save(fig,'ch29_pope_spectrum',params=dict(C=C,p0=p0,cL=cL,beta=beta,ceta=ceta,Re_lambda=Rls,note='L,eta of f_L,f_eta retuned so that int E=k, 2 nu int k^2 E=eps'))
m=setup(120); E=m['E']; kin=m['kin']; up2=2*kin/3; E11,E22=oned(E)
print('check int E11/up2',tz(E11,k)/up2,tz(E22,k)/up2)
lf2=2*up2/tz(k**2*E11,k); lg2=2*up2/tz(k**2*E22,k); print('lam_f',np.sqrt(lf2),'lam_g',np.sqrt(lg2),'ratio',np.sqrt(lf2/lg2),'15 up2/lg2 (eps=1)',15*up2/lg2)
r=np.logspace(-1,3.7,500)
f=np.array([tz(E11*np.cos(k*x),k) for x in r])/up2
g=f+0.5*r*np.gradient(f,r); L11=tz(f,r); L22=tz(g,r)
print('L11',L11,'L22',L22,'L11/L',L11/m['L'],'L=',m['L'],'Re_lambda',np.sqrt(up2)*np.sqrt(lg2))
fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
ax[0].semilogx(r/L11,f,'k',label=r'$f(r)$ longitudinal');ax[0].semilogx(r/L11,g,'r--',label=r'$g(r)$ transverse')
ax[0].axhline(0,color='0.6',lw=.6);ax[0].set_xlabel(r'$r/L_{11}$');ax[0].set_ylabel('correlation coefficient');ax[0].legend();ax[0].set_xlim(1e-3,30);ax[0].text(.03,.05,'(a)',transform=ax[0].transAxes)
rr=r<1.3*np.sqrt(lf2); lf=np.sqrt(lf2); lg=np.sqrt(lg2)
ax[1].plot(r[rr]/lf,f[rr],'k',label=r'$f$');ax[1].plot(r[rr]/lf,1-r[rr]**2/lf2,'b:',label=r'$1-r^2/\lambda_f^2$')
ax[1].plot(r[rr]/lf,g[rr],'r--',label=r'$g$');ax[1].plot(r[rr]/lf,1-r[rr]**2/lg2,'c-.',label=r'$1-r^2/\lambda_g^2$')
ax[1].set_xlabel(r'$r/\lambda_f$');ax[1].set_ylabel('correlation coefficient');ax[1].set_ylim(0,1.02);ax[1].legend(loc='lower left');ax[1].text(.6,.9,'(b)',transform=ax[1].transAxes)
fs.save(fig,'ch29_fg',params=dict(Re_lambda=120,model='Pope'))
fig,ax=plt.subplots(figsize=(4.8,3.4))
ax.loglog(k,E11,'k',label=r'$E_{11}(k_1)$ longitudinal');ax.loglog(k,E22,'r--',label=r'$E_{22}(k_1)$ transverse');ax.loglog(k,E,'b-.',label=r'$E(k)$ three-dimensional')
ax.set_xlabel(r'$k\eta$ or $k_1\eta$');ax.set_ylabel(r'spectra$/(\varepsilon\nu^5)^{1/4}$');ax.set_xlim(1e-3,2);ax.set_ylim(1e-6,1e5);ax.legend()
fs.save(fig,'ch29_1d_spectra',params=dict(Re_lambda=120))
for a in (0.003,0.01,0.03,0.1): i=np.argmin(abs(k-a)); print('k1eta',a,'E22/E11',E22[i]/E11[i],'E11/E',E11[i]/np.interp(a,k,E))
print('Table Re_lam, Re_L, L/eta, lam_g/eta, L/lam_g, L11/L')
for Rl in (30,60,120,240,480,1000,10000):
    ReL=3*Rl**2/20; print(Rl,round(ReL),round(ReL**.75,1),round(10**.5*ReL**.25,1),round(ReL**.5/10**.5,1))
