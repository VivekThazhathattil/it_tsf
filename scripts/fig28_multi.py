"""ch28 multiphase / MHD / non-Newtonian figures."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.optimize import brentq
nu_a,rho_a=1.5e-5,1.2;nu_w,rho_w=1.0e-6,1000.;g=9.81
def vt(d,rp,rf,nu):
    CD=lambda Re:24/Re*(1+0.15*Re**0.687)
    f=lambda v:(rp-rf)*g*np.pi/6*d**3-0.5*rf*v**2*np.pi/4*d**2*CD(max(v*d/nu,1e-12))
    return brentq(f,1e-12,50)
dd=np.logspace(-6,-3.5,60)
fig,ax=plt.subplots(1,2,figsize=(7.6,3.2))
v1=[vt(d,1000,rho_a,nu_a) for d in dd];v1s=(1000-rho_a)*g*dd**2/(18*rho_a*nu_a)
v2=[vt(d,2650,rho_w,nu_w) for d in dd];v2s=(2650-1000)*g*dd**2/(18*rho_w*nu_w)
ax[0].loglog(dd*1e6,v1,'k-',label='water drop in air (drag law)');ax[0].loglog(dd*1e6,v1s,'k:',label='Stokes');ax[0].loglog(dd*1e6,v2,'r--',label='sand grain in water (drag law)');ax[0].loglog(dd*1e6,v2s,'r:',label='Stokes')
ax[0].set_xlabel(r'diameter $d$ ($\mu$m)');ax[0].set_ylabel(r'terminal speed $v_t$ (m/s)');ax[0].legend(fontsize=6.5)
print('100um drop',vt(100e-6,1000,rho_a,nu_a),(1000-rho_a)*g*1e-8/(18*rho_a*nu_a),'  Re',vt(100e-6,1000,rho_a,nu_a)*1e-4/nu_a)
print('100um sand',vt(100e-6,2650,rho_w,nu_w),v2s[np.argmin(abs(dd-1e-4))])
# particle response to oscillating fluid
x=np.logspace(-2,2,200);ax[1].loglog(x,1/np.sqrt(1+x**2),'k-',label=r'amplitude ratio $|u_p|/|u_f|$')
ax[1].loglog(x,x/np.sqrt(1+x**2)*0+ (x/np.sqrt(1+x**2)),'r--',label=r'lag, $|u_f-u_p|/|u_f|$');ax[1].set_xlabel(r'$\omega\tau_p$ (= Stokes number of the oscillation)');ax[1].set_ylabel('ratio');ax[1].legend(fontsize=7);ax[1].set_ylim(1e-2,3)
fig.tight_layout();fs.save(fig,'ch28_settling',params=dict(drag='Schiller-Naumann'))
# clustering in a steady cellular flow
def sim(St,N=4000,T=60,seed=1):
    rng=np.random.default_rng(seed);x=rng.uniform(0,2*np.pi,(N,2));u0=np.sin(x[:,0])*np.cos(x[:,1]),-np.cos(x[:,0])*np.sin(x[:,1])
    v=np.array(u0).T.copy();dt=0.01
    fl=lambda p:np.array([np.sin(p[:,0])*np.cos(p[:,1]),-np.cos(p[:,0])*np.sin(p[:,1])]).T
    for _ in range(int(T/dt)):
        a=(fl(x)-v)/St;v=v+dt*a;x=x+dt*v   # semi-implicit-ish Euler with small dt
        x=np.mod(x,2*np.pi)
    return x
fig,ax=plt.subplots(1,4,figsize=(9.0,2.4))
for a,St in zip(ax,[0.01,0.1,0.5,3.0]):
    x=sim(St if St>=0.05 else 0.05)
    if St<0.05: x=sim(0.02)
    a.plot(x[:,0],x[:,1],'k.',ms=0.8);a.set_aspect('equal');a.set_title('')
    a.set_xlabel(r'$x$');a.text(0.2,6.45,r'$\mathrm{St}=%g$'%St if St>=0.05 else r'$\mathrm{St}=0.02$',fontsize=8);a.set_xlim(0,2*np.pi);a.set_ylim(0,2*np.pi+0.5)
ax[0].set_ylabel(r'$y$')
fig.tight_layout();fs.save(fig,'ch28_cluster',params=dict(flow='u=(sin x cos y, -cos x sin y)',N=4000))
# Hartmann
y=np.linspace(-1,1,300)
fig,ax=plt.subplots(1,3,figsize=(9.2,3.1))
for Ha,c,ls in zip([0.01,2,5,20],'krbm',LS):
    u=(np.cosh(Ha)-np.cosh(Ha*y))/(np.cosh(Ha)-1);um=(np.cosh(Ha)-np.sinh(Ha)/Ha)/(np.cosh(Ha)-1)
    ax[0].plot(y,u/um,c=c,ls=ls,label=r'$\mathrm{Ha}=%g$'%Ha if Ha>0.1 else r'$\mathrm{Ha}\to0$')
ax[0].set_xlabel(r'$y/L$');ax[0].set_ylabel(r'$u/\bar u$');ax[0].legend(fontsize=7,loc='lower center')
Hs=np.logspace(-1,2.5,100);ax[1].loglog(Hs,np.where(Hs<1e-9,1,Hs/(Hs/np.tanh(Hs))),'k-',label='')
# pressure gradient ratio relative to Hagen-Poiseuille at same mean flow: G(Ha)/G(0)= Ha^2/ (3(1-tanh(Ha)/Ha)) *... compute exactly
um=lambda H:(np.cosh(H)-np.sinh(H)/H)/(np.cosh(H)-1)  # per unit u0; G = u0 * H^2... dimensionless: u0=G L^2/(mu) * 1/(Ha^2) *... use ratio at fixed ubar
Gr=lambda H:(H**2/(1-np.tanh(H/2)*0-0))/1
# exact: ratio G(Ha)/G(0) at same ubar = (Ha^2 /3) * (u_m ratio): G ~ mu u0 Ha^2/L^2 ... with u0 = G/(sigma B^2) -> ubar = G/(sigma B^2) * um(H); G(Ha)/G(0)= [ubar sigma B^2/um(H)]/[3 mu ubar/L^2] = Ha^2/(3 um(H))
ratio=Hs**2/(3*(1-np.tanh(Hs)/Hs));ax[1].cla();ax[1].loglog(Hs,ratio,'k-');ax[1].loglog(Hs,Hs**2/3,'r--',label=r'$\mathrm{Ha}^2/3$ (large Ha)')
ax[1].set_xlabel(r'Hartmann number $\mathrm{Ha}$');ax[1].set_ylabel(r'pressure-drop ratio $G/G_0$');ax[1].legend(fontsize=7)
print('G ratio Ha=20',400/(3*(1-np.tanh(20)/20)),'Ha=2',4/(3*(1-np.tanh(2)/2)),'Ha=5',25/(3*(1-np.tanh(5)/5)))
# power-law
for n,c,ls in zip([0.5,1,1.5],'krb',LS):
    r=np.linspace(0,1,200);prof=(3*n+1)/(n+1)*(1-r**((n+1)/n));ax[2].plot(r,prof,c=c,ls=ls,label=r'$n=%g$'%n)
ax[2].set_xlabel(r'$r/R$');ax[2].set_ylabel(r'$u/U_b$');ax[2].legend(fontsize=7)
fig.tight_layout();fs.save(fig,'ch28_mhd_powerlaw')
# Virk
Re=np.logspace(3,6,200);f=np.full_like(Re,0.005)
for _ in range(100): f=1/(4.0*np.log10(Re*np.sqrt(f))-0.4)**2
fl=np.where(Re<2300,16/Re,np.nan)
fv=np.full_like(Re,0.003)
for _ in range(200): fv=1/(19.0*np.log10(Re*np.sqrt(fv))-32.4)**2
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.loglog(Re,4*f,'k-',label='Newtonian (Prandtl)');ax.loglog(Re,4*fv,'r--',label='Virk maximum-drag-reduction asymptote')
ax.loglog(Re[Re<3000],64/Re[Re<3000],'b-.',label='laminar $64/\\mathrm{Re}$')
ax.set_xlabel(r'$\mathrm{Re}=U_bD/\nu$');ax.set_ylabel(r'Darcy friction factor $f$');ax.legend(fontsize=7);ax.set_ylim(2e-3,0.1)
fs.save(fig,'ch28_virk')
i=np.argmin(abs(Re-1e5));print('Re=1e5 Newt Darcy',4*f[i],'Virk',4*fv[i],'ratio',fv[i]/f[i],'Re=1e4',4*f[np.argmin(abs(Re-1e4))],4*fv[np.argmin(abs(Re-1e4))])
