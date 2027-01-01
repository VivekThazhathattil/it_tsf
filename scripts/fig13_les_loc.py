from figstyle import *
from figmodel import *
cols=list(C.values())
# (a) fraction of TKE resolved vs cutoff, (b) spectrum with cutoff, (c) pressure in Lamb-Oseen vortex
Rl=250;ReL=3*Rl**2/20;kap,E,nu,eta=model(ReL);k=tz(E,kap);eps=2*nu*tz(kap**2*E,kap);L=k**1.5/eps
from scipy.integrate import cumulative_trapezoid as ct
cum=ct(E,kap,initial=0)/k
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9));kc=1/(L/20)
ax[0].loglog(kap*L,E/(k*L),'k-');m=kap<=kc;ax[0].fill_between(kap[m]*L,E[m]/(k*L),1e-9,color='0.85');ax[0].axvline(kc*L,color='r',ls='--')
ax[0].text(0.7,1e-6,'resolved',fontsize=8);ax[0].text(kc*L*1.3,1e-1,'modelled\n(SGS)',fontsize=8,color='r');ax[0].text(kc*L*0.5,2e-9*1e2,r'$\kappa_c$',color='r',fontsize=9)
ax[0].set_xlabel(r'$\kappa L$');ax[0].set_ylabel(r'$E/(kL)$');ax[0].set_xlim(0.1,3e3);ax[0].set_ylim(1e-9,3)
for i,Lc in enumerate([5,10,20,50]):
    pass
kcs=np.logspace(0,3.2,200)/L;res=np.interp(kcs,kap,cum)
ax[1].semilogx(kcs*L,res,'r-',label=r'$k_{res}/k$');ax[1].set_xlabel(r'$\kappa_cL$');ax[1].set_ylabel(r'resolved fraction')
flux=1-2*nu*np.interp(kcs,kap,ct(kap**2*E,kap,initial=0))/eps
ax[1].semilogx(kcs*L,flux,'k--',label=r'$\Pi(\kappa_c)/\varepsilon$ (spectral flux)');ax[1].legend(fontsize=7,loc='center right');ax[1].set_ylim(0,1.05);ax[1].set_xlim(1,1.6e3)
fig.tight_layout();save(fig,'ch13_les_cutoff',params=dict(Re_lambda=Rl,kc_L=kc*L,model='Pope model spectrum'))
print('resolved at kc',np.interp(kc,kap,cum),'kcL',kc*L)
# pressure in Lamb-Oseen vortex
r=np.linspace(1e-4,8,4000);v=(1-np.exp(-r**2))/r*1/(2*np.pi)*2*np.pi;p=-np.concatenate([np.cumsum((v**2/r)[::-1])[::-1][1:]*(r[1]-r[0]),[0]])
fig,ax=plt.subplots(figsize=(4.8,3.0));ax.plot(r,v/v.max(),'k-',label=r'$v_\theta/v_{max}$');ax.plot(r,p/abs(p).max(),'r--',label=r'$p/|p_{min}|$')
ax.axhline(0,color='gray',lw=0.5);ax.set_xlabel(r'$r/r_c$');ax.set_ylabel('normalised');ax.set_xlim(0,6);ax.set_ylim(-1.05,1.05);ax.legend(fontsize=8,loc='center right')
fig.tight_layout();save(fig,'ch13_pressure_vortex',params=dict(profile='Lamb-Oseen, cyclostrophic balance dp/dr=rho v^2/r'))
print('p_min/(rho v_max^2)',p.min()/v.max()**2)
# localized vs global small scales
x=np.linspace(0,1,4001);d=0.01;rng=np.random.default_rng(3)
u1=np.tanh((x-0.5)/d)
ph=rng.uniform(0,2*np.pi,400);ks=np.arange(1,401);u2=sum(ks[i]**(-5/6)*np.cos(2*np.pi*ks[i]*x+ph[i]) for i in range(400))
u2/=abs(u2).max()
fig,ax=plt.subplots(2,1,figsize=(5.8,3.8),sharex=True)
ax[0].plot(x,u1,'r-');xg=np.concatenate([np.linspace(0,0.4,13),np.linspace(0.4,0.6,61)[1:],np.linspace(0.6,1,13)[1:]]);ax[0].plot(xg,np.tanh((xg-0.5)/d),'k.',ms=3)
ax[0].set_ylabel(r'$u$');ax[0].set_ylim(-1.3,1.3)
ax[1].plot(x,u2,'r-',lw=0.7);xu=np.linspace(0,1,201);ax[1].plot(xu,np.interp(xu,x,u2),'k.',ms=3);ax[1].set_ylabel(r'$u$');ax[1].set_xlabel(r'$x/L$');ax[1].set_xlim(0,1)
fig.tight_layout();save(fig,'ch13_local_vs_global',params=dict(front_width=d,modes=400,slope='-5/3 energy spectrum, random phases'))
