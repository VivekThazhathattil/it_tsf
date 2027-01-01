"""Extra explanatory figures for chapter 12 (RANS closures)."""
from figstyle import *
from scipy.optimize import brentq
rng=np.random.default_rng(12)
# 1 Reynolds decomposition: synthetic probe signal, u'-v' scatter
N=4000; t=np.linspace(0,2,N); rho=-0.4
z1=np.convolve(rng.standard_normal(N+60),np.ones(30)/30**.5,'valid')[:N]; z2=np.convolve(rng.standard_normal(N+60),np.ones(30)/30**.5,'valid')[:N]
z1/=z1.std(); z2/=z2.std(); up=z1; vp=rho*z1+np.sqrt(1-rho**2)*z2; U=10.0; u=U+up
print('uv',np.mean(up*vp),'u2',np.mean(up**2),'mean u',u.mean())
fig,ax=plt.subplots(1,2,figsize=(8.4,3.0))
ax[0].plot(t[:2000]*0.5,u[:2000],'k-',lw=.8); ax[0].axhline(U,c='r',ls='--'); ax[0].set_xlabel(r'$t$ [s]'); ax[0].set_ylabel(r'$u$ [m/s]')
ax[0].annotate(r'$U=\langle u\rangle=10$',(0.05,U),xytext=(0.12,12.4),color='r',arrowprops=dict(arrowstyle='->',color='r'),fontsize=9)
ax[1].plot(up[::8],vp[::8],'k.',ms=2.5); ax[1].axhline(0,c='b',ls='--',lw=.7); ax[1].axvline(0,c='b',ls='--',lw=.7)
ax[1].set_xlabel(r"$u'$ [m/s]"); ax[1].set_ylabel(r"$v'$ [m/s]"); ax[1].set_xlim(-3.5,3.5); ax[1].set_ylim(-3.5,3.5); ax[1].text(-3.3,2.7,r"$\langle u'v'\rangle=%.2f\ \mathrm{m^2/s^2}$"%np.mean(up*vp),fontsize=9)
fig.tight_layout(); save(fig,'ch12_reynolds_decomp',params=dict(seed=12,rho=rho,note='synthetic signals, correlation -0.4'))
# 2 where energy and dissipation live (Pope model spectrum)
def Pope(k,L,eta,C=1.5,p0=2,cL=6.78,beta=5.2,ce=0.4,eps=1):
    fL=(k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe=np.exp(-beta*(((k*eta)**4+ce**4)**.25-ce)); return C*eps**(2/3)*k**(-5/3)*fL*fe
Re=1e5; L=1.0; eps=1.0; nu=L**(4/3)*eps**(1/3)/Re; nu=1/Re; eta=(nu**3/eps)**.25
k=np.logspace(-0.5,np.log10(3/eta),4000); E=Pope(k,L,eta,eps=eps); D=2*nu*k**2*E
cE=np.cumsum(E*np.gradient(k)); cD=np.cumsum(D*np.gradient(k)); cE/=cE[-1]; cD/=cD[-1]
kE=k[np.searchsorted(cE,0.5)]; kD=k[np.searchsorted(cD,0.5)]; print('eta',eta,'half energy k*L',kE*L,'half dissip k*eta',kD*eta,'k*L',kD*L, 'frac eps in k>10/L... ')
print('energy fraction at k eta>0.1',1-cE[np.searchsorted(k,0.1/eta)],'diss fraction',1-cD[np.searchsorted(k,0.1/eta)])
fig,ax=plt.subplots(1,2,figsize=(8.4,3.0))
ax[0].loglog(k*eta,E/E.max(),'k-',label=r'energy $E(k)$'); ax[0].loglog(k*eta,D/D.max(),'r--',label=r'dissipation $2\nu k^2E(k)$')
ax[0].set_xlabel(r'$k\eta$'); ax[0].set_ylabel('normalised by own maximum'); ax[0].set_ylim(1e-6,2); ax[0].legend(loc='lower left',fontsize=8)
ax[1].semilogx(k*eta,cE,'k-',label='energy'); ax[1].semilogx(k*eta,cD,'r--',label='dissipation'); ax[1].set_xlabel(r'$k\eta$'); ax[1].set_ylabel('cumulative fraction up to $k$'); ax[1].legend(loc='upper left',fontsize=8)
fig.tight_layout(); save(fig,'ch12_energy_vs_dissipation',params=dict(Re_L=Re,model='Pope model spectrum')); 
# 3 anisotropy
fig,ax=plt.subplots(figsize=(4.6,3.0)); lab=[r"$\langle u'^2\rangle^+$",r"$\langle v'^2\rangle^+$",r"$\langle w'^2\rangle^+$"]; meas=np.array([4,0.8,1.4]); bou=np.full(3,2*meas.sum()/2/3*1.0)
k_=meas.sum()/2; bou=np.full(3,2*k_/3); print('k+',k_,'bou',bou)
x=np.arange(3); ax.bar(x-0.19,meas,0.38,color='w',edgecolor='k',hatch='///',label='measured (log layer)'); ax.bar(x+0.19,bou,0.38,color='w',edgecolor='r',hatch='\\\\',label='Boussinesq: $2k/3$')
ax.set_xticks(x); ax.set_xticklabels(lab); ax.set_ylabel(r'normal stress $/u_\tau^2$'); ax.legend(fontsize=8); fig.tight_layout(); save(fig,'ch12_aniso_bars',params=dict(values=[4,0.8,1.4]))
# 4 wall profile with first node
kap=0.41; B=5.2
def spald(up): return up+np.exp(-kap*B)*(np.exp(kap*up)-1-kap*up-(kap*up)**2/2-(kap*up)**3/6)
up=np.linspace(0.01,25,2000); yp=spald(up)
fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.semilogx(yp,up,'k-',label="Spalding's law of the wall"); ax.semilogx(yp[yp<12],yp[yp<12],'b:',label=r'$U^+=y^+$'); ax.semilogx(yp[yp>20],np.log(yp[yp>20])/kap+B,'r--',label=r'$\kappa^{-1}\ln y^++5.2$')
for y1,c,m,l in [(1,'b','o','wall-resolved first node'),(5,'m','s','worst: buffer layer'),(100,'g','^','wall-function first node')]:
    ax.semilogx([y1],[np.interp(y1,yp,up)],c+m,ms=7,label=l)
ax.set_xlim(0.5,2000); ax.set_ylim(0,28); ax.set_xlabel(r'$y^+$'); ax.set_ylabel(r'$U^+$'); ax.legend(fontsize=7.5,loc='upper left'); fig.tight_layout(); save(fig,'ch12_wall_nodes',params=dict(kappa=kap,B=B))
# 5 eddy scaling for air BL
nu=1.5e-5; Lg=0.1; u0=1.0; ep=u0**3/Lg; eta=(nu**3/ep)**.25; ue=(nu*ep)**.25; te=(nu/ep)**.5; print('eta',eta,'u_eta',ue,'tau_eta',te)
l=np.logspace(np.log10(eta),np.log10(Lg),200); ul=(ep*l)**(1/3); tl=l/ul
fig,ax=plt.subplots(1,2,figsize=(8.4,3.0)); ax[0].loglog(l*1e3,ul,'k-'); ax[0].set_xlabel(r'eddy size $\ell$ [mm]'); ax[0].set_ylabel(r'$u(\ell)=(\epsilon\ell)^{1/3}$ [m/s]')
ax[1].loglog(l*1e3,tl*1e3,'r-'); ax[1].set_xlabel(r'eddy size $\ell$ [mm]'); ax[1].set_ylabel(r'turnover time $\tau(\ell)$ [ms]')
for a,(xv,yv,s) in zip(ax,[(Lg*1e3,1.0,r'$L$'),(Lg*1e3,Lg/1.0*1e3,r'$L$')]): pass
ax[0].plot([eta*1e3,Lg*1e3],[ue,1.0],'bo'); ax[0].text(eta*1e3*1.3,ue*0.8,r'$\eta$',color='b'); ax[0].text(Lg*1e3*0.4,0.7,r'$L$',color='b')
ax[1].plot([eta*1e3,Lg*1e3],[te*1e3,100],'bo'); ax[1].text(eta*1e3*1.3,te*1e3*0.7,r'$\eta$',color='b'); ax[1].text(Lg*1e3*0.4,60,r'$L$',color='b')
fig.tight_layout(); save(fig,'ch12_eddy_scaling',params=dict(nu=nu,L=Lg,u=u0))
# 6 SA fv1
chi=np.logspace(-1,2,300); fv1=chi**3/(chi**3+7.1**3); fig,ax=plt.subplots(figsize=(4.8,3.0)); ax.semilogx(chi,fv1,'k-',label=r'$f_{v1}=\nu_t/\tilde\nu$'); ax.semilogx(chi,chi*fv1,'r--',label=r'$\nu_t/\nu=\chi f_{v1}$'); ax.set_yscale('log'); ax.set_ylim(1e-4,200)
ax.semilogx(chi,chi,'b:',label=r'$\tilde\nu/\nu=\chi$'); ax.set_xlabel(r'$\chi=\tilde\nu/\nu$'); ax.legend(fontsize=8); fig.tight_layout(); save(fig,'ch12_sa_fv1',params=dict(cv1=7.1)); print('fv1(3)',3**3/(27+7.1**3),'fv1(10)',1000/(1000+7.1**3))
# 7 thermal sublayer vs Pr
Pr=np.logspace(-2,3,200); fig,ax=plt.subplots(figsize=(4.8,3.0)); ax.loglog(Pr,Pr**(-1/3),'k-'); ax.axhline(1,c='b',ls=':')
for p,n in [(0.01,'liquid metal'),(0.71,'air'),(7,'water'),(500,'oil')]: ax.plot(p,p**(-1/3),'ro'); ax.text(p*1.2,p**(-1/3)*1.15,n,fontsize=8)
ax.set_xlabel(r'Prandtl number $\mathrm{Pr}$'); ax.set_ylabel(r'$\delta_T/\delta_\nu\sim\mathrm{Pr}^{-1/3}$'); ax.set_ylim(0.05,6); fig.tight_layout(); save(fig,'ch12_thermal_layer',params=dict(scaling='Pr^-1/3'))
# 8 DNS cost
Rl=np.logspace(3,7,100); fig,ax=plt.subplots(figsize=(4.8,3.0)); ax.loglog(Rl,Rl**(9/4),'k-',label=r'$N\sim Re_L^{9/4}$ (grid points)'); ax.loglog(Rl,Rl**(3/4),'r--',label=r'$L/\eta\sim Re_L^{3/4}$')
ax.plot(6.7e3,(6.7e3)**(9/4),'bo'); ax.text(1e4,(6.7e3)**(9/4)*0.3,r'example: $Re_L=6.7\times10^3$',fontsize=8,color='b'); ax.set_xlabel(r'$Re_L=u'+"'"+r'L/\nu$'); ax.legend(fontsize=8); fig.tight_layout(); save(fig,'ch12_dns_cost',params=dict(note='scaling only, prefactor 1'))
print((6.7e3)**(9/4), (6.7e3)**.75)
