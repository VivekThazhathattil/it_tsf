from figstyle import *
B=5.9; S=0.589/B; x0=2.; x=np.linspace(0,80,500)
ss=lambda t:np.clip(t,0,1)**2*(3-2*np.clip(t,0,1))
def prof(g): # slope of U0/Uc is reduced by g(x)
    s=(x-x0)/B; sl=np.gradient(np.maximum(s,0),x)  # base slope
    base=np.where(x>x0,(1/B)*g,0); r=np.cumsum(base)*(x[1]-x[0]); return (r**4+1)**.25 if False else np.sqrt(1+r**2*1.0) if False else (1+np.maximum(r,0)**4)**.25
ideal=lambda: ((np.maximum((x-x0)/B,0))**4+1)**.25
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(x,ideal(),'k',lw=2,label='self-similar law ($B_u=5.9$)')
for xs,f,l,c,lab in [(45,.8,'--','r','sponge/outflow damping from $x/D=45$'),(25,.5,'-.','b','resolution loss (coarse far field) from $x/D=25$')]:
    g=1-f*ss((x-xs)/20); s=np.cumsum(np.where(x>x0,g,0))*(x[1]-x[0])/B; ax.plot(x,(np.maximum(s,0)**4+1)**.25,color=c,ls=l,label=lab)
ax.set(xlabel=r'$x/D$',ylabel=r'$U_0/U_c$',xlim=(0,80),ylim=(0,14)); ax.legend(fontsize=7,loc='upper left'); fig.tight_layout(); save(fig,'ch15_jet_centerline',params={'B':B,'x0':x0,'note':'illustrative model'})
# profiles
eta=np.linspace(0,3,300); gs=np.exp(-np.log(2)*eta**2); sc=(1+(np.sqrt(2)-1)*eta**2)**-2
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(eta,gs,'r',label='Gaussian'); ax[0].plot(eta,sc,'b--',label='constant-$\\nu_T$ (Schlichting) solution'); ax[0].set(xlabel=r'$r/r_{1/2}$',ylabel=r'$U/U_c$',xlim=(0,3),ylim=(0,1.05)); ax[0].legend(fontsize=7)
ax[1].semilogy(eta,gs,'r'); ax[1].semilogy(eta,sc,'b--'); ax[1].set(xlabel=r'$r/r_{1/2}$',ylabel=r'$U/U_c$',xlim=(0,3),ylim=(1e-3,1.5))
fig.tight_layout(); save(fig,'ch15_jet_profiles')
# spectra model
f=np.logspace(-2,2,600); Re=1e5
def E(f,xD,u=0.25):  # f in units of Uc/r12 ; returns E*Uc/r12/Uc^2 ... normalised by Uc^2 r12/Uc
    tau=0.5/0.6; fe=127.*(Re/1e5)**0.75*(0.0736*Re/ 7360)**0*1
    return 4*u**2*tau/(1+70.7*(f*tau)**2)**(5/6)*np.exp(-2*(f*tau/127)**(4/3))
fig,ax=plt.subplots(1,2,figsize=(6.8,3.0))
for xD,l,c in [(5,'-','k'),(10,'--','r'),(20,'-.','b'),(40,':','m')]:
    Uc=B/(xD-x0); r12=S*(xD-x0); fD=f*Uc/r12*1 # f r12/Uc = f -> f D/U0 = f*(Uc/U0)*(D/r12)
    fD=f*Uc/r12; Ef=E(f,xD)*Uc**2*r12/Uc  # in U0^2 D/U0 units
    ax[0].loglog(fD,np.maximum(Ef,1e-30)*1,color=c,ls=l,label='$x/D=%d$'%xD)
    ax[1].loglog(f,E(f,xD),color=c,ls=l)
fc=lambda dx,xD:0.6*(B/(xD-x0))/(2*dx)
ax[0].set(xlabel=r'$fD/U_0$',ylabel=r'$E_u(f)\,U_0/(U_0^2D)$',xlim=(1e-2,50),ylim=(1e-9,1)); ax[0].legend(fontsize=7,loc='lower left')
ax[1].set(xlabel=r'$f r_{1/2}/U_c$',ylabel=r'$E_u(f)\,U_c/(U_c^2\,r_{1/2})$',xlim=(1e-2,100),ylim=(1e-9,3))
fig.tight_layout(); save(fig,'ch15_jet_spectra',params={'model':'von Karman 1D spectrum, u/Uc=0.25, Taylor U_conv=0.6Uc','Re_D':Re})
# grid cut-off on the spectrum
fig,ax=plt.subplots(figsize=(5.2,3.2)); xD=15; Uc=B/(xD-x0); r12=S*(xD-x0); fD=f*Uc/r12; Ef=E(f,xD)*Uc*r12
ax.loglog(fD,Ef,'k',lw=2,label='fully resolved (model)')
for dx,l,c in [(0.05,'--','r'),(0.1,'-.','b'),(0.25,':','m')]:
    fcut=0.6*Uc/(2*dx); ax.loglog(fD,Ef*np.exp(-(fD/fcut)**4*0+-(fD/(fcut/1.0))**2),color=c,ls=l,label=r'$\Delta x/D=%.2f$: $f_c D/U_0=%.2f$'%(dx,fcut))
ax.set(xlabel=r'$fD/U_0$',ylabel=r'$E_u\,/\,(U_0D)$',xlim=(1e-2,30),ylim=(1e-9,1)); ax.legend(fontsize=7,loc='lower left'); fig.tight_layout(); save(fig,'ch15_jet_gridcut')
