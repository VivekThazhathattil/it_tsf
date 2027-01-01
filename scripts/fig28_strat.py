"""ch28 stratified figures: internal-wave dispersion, Thorpe sorting, scale hierarchy vs Re_b, plume."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
# (a) dispersion: omega/N = cos(theta); cg magnitude
th=np.linspace(0,90,200);t=np.radians(th)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(th,np.cos(t),'k-');ax[0].set_xlabel(r'angle $\theta$ of wavevector from horizontal (deg)');ax[0].set_ylabel(r'$\omega/N$ (or $\omega/2\Omega$)')
ax[0].plot([60],[0.5],'ro');ax[0].text(62,0.52,r'$\omega=0.5N$',color='r',fontsize=8)
# |cg|/(N/k) = sin(theta); |cp|=cos(theta) N/k
ax[1].plot(th,np.cos(t),'b--',label=r'$|c_p|\,k/N$');ax[1].plot(th,np.sin(t),'r-',label=r'$|c_g|\,k/N$')
ax[1].set_xlabel(r'angle $\theta$ (deg)');ax[1].set_ylabel('speed in units of $N/k$');ax[1].legend()
fig.tight_layout();fs.save(fig,'ch28_igw')
# (b) Thorpe: synthetic overturning billow profile
z=np.linspace(0,10,2000)
rho0=-0.1*(z-5)  # stable stratification: lighter above -> rho decreases with z : rho = -0.1*(z-5)
dz=2.0*np.exp(-((z-5)/1.3)**2)*np.sin(2*np.pi*(z-5)/2.6)  # displacement field producing an overturn
zs=z+0.0
# observed profile: rho_obs(z)=rho0(z - dz) (parcels displaced), only within billow
rho=rho0(z-dz) if callable(rho0) else -0.1*((z-dz)-5)
order=np.argsort(-rho)   # sort heaviest first -> bottom
rho_sorted=np.sort(rho)[::-1]
zsorted=z[np.argsort(np.argsort(-rho))]  # position each sample would have
Td=zsorted-z   # Thorpe displacement: z_sorted - z_obs of each sample
LT=np.sqrt(np.mean(Td**2))
fig,ax=plt.subplots(1,3,figsize=(8.6,3.2),sharey=True)
ax[0].plot(rho,z,'k-',label='measured');ax[0].plot(rho_sorted,z,'r--',label='sorted (stable)');ax[0].set_xlabel(r'density anomaly (arb. units)');ax[0].set_ylabel(r'height $z$ (m)');ax[0].legend(fontsize=7,loc='upper right')
# sorted profile: heaviest at bottom
ax[1].plot(Td,z,'b-');ax[1].set_xlabel(r'Thorpe displacement $d$ (m)')
ax[2].plot(np.cumsum(Td**2)/np.sum(Td**2),z,'m-');ax[2].set_xlabel('cumulative share of $d^2$')
fs.save(fig,'ch28_thorpe');print('Thorpe rms (whole profile) %.3f; overturn thickness '%LT, 'max |d|',np.abs(Td).max())
# (c) scale hierarchy vs buoyancy Reynolds number
Reb=np.logspace(-1,4,200)
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.loglog(Reb,Reb**0.75,'k-',label=r'$L_O/\eta=\mathrm{Re}_b^{3/4}$')
ax.loglog(Reb,Reb**0.5,'r--',label=r'$L_O/L_\nu=\mathrm{Re}_b^{1/2}$')
ax.axhline(1,color='gray',lw=.6)
for x0,lab in [(1,'1'),(20,'20'),(200,'200')]: ax.axvline(x0,color='b',ls=':',lw=.8)
ax.text(1.1,2e3,'viscous\n–strat.',fontsize=7);ax.text(2.2,2e3,'anisotropic',fontsize=7);ax.text(40,2e3,'transitional',fontsize=7);ax.text(300,2e3,'isotropic inertial range',fontsize=7)
ax.set_xlabel(r'buoyancy Reynolds number $\mathrm{Re}_b=\varepsilon/(\nu N^2)$');ax.set_ylabel('scale ratio');ax.legend(loc='lower right');ax.set_ylim(0.1,1e4)
fs.save(fig,'ch28_scales')
# (d) plume: MTT
g=9.81
alpha=0.1;F=0.5  # buoyancy flux m^4/s^3 
zz=np.linspace(0.2,20,300)
b=6*alpha/5*zz
w=(5/(6*alpha))*(9*alpha*F/(10*np.pi))**(1/3)*zz**(-1/3)
gp=F/(np.pi*b**2*w)
# verify with ODE
from scipy.integrate import solve_ivp
def rhs(z,y):
    Q,M,Fl=y; bb=Q/np.sqrt(M); ww=M/Q; return [2*alpha*np.sqrt(np.pi)*np.sqrt(M)*0+2*alpha*np.sqrt(np.pi*M)*1 if False else 2*alpha*np.sqrt(np.pi)*np.sqrt(M),Fl/Q*Q*0+ (Fl/ (np.pi*bb**2*ww))*np.pi*bb**2*Q/Q*0+ (Fl*Q/M)*0 + (Fl/(np.pi*bb**2*ww))*np.pi*bb**2, 0]
# direct top-hat variables: V=b^2 w (vol flux/pi), Mo=b^2 w^2, Fl=b^2 w g'=F/pi ; db: dV/dz=2 alpha b w
def rhs2(z,y):
    V,Mo=y;Fp=F/np.pi;bb=V/np.sqrt(Mo);ww=Mo/V;gpp=Fp/V
    return [2*alpha*bb*ww,bb**2*gpp]
z0=0.2;b0=6*alpha/5*z0;w0=(5/(6*alpha))*(9*alpha*F/(10*np.pi))**(1/3)*z0**(-1/3)
sol=solve_ivp(rhs2,[z0,20],[b0**2*w0,b0**2*w0**2],dense_output=True,rtol=1e-9)
V,Mo=sol.sol(zz);bn=V/np.sqrt(Mo);wn=Mo/V
print('plume check b err',np.max(abs(bn-b)/b),'w err',np.max(abs(wn-w)/w))
fig,ax=plt.subplots(1,3,figsize=(8.6,3.0))
ax[0].plot(zz,2*b,'k-');ax[0].set_xlabel(r'height $z$ (m)');ax[0].set_ylabel(r'plume diameter $2b$ (m)')
ax[1].plot(zz,w,'r--');ax[1].set_xlabel(r'height $z$ (m)');ax[1].set_ylabel(r'centre-line scale speed $w$ (m/s)')
ax[2].plot(zz,np.pi*b**2*w,'b-.');ax[2].set_xlabel(r'height $z$ (m)');ax[2].set_ylabel(r'volume flux $\pi b^2 w$ (m$^3$/s)')
fig.tight_layout();fs.save(fig,'ch28_plume',params=dict(alpha=alpha,F=F))
print('at z=10: b',6*alpha/5*10,'w',(5/(6*alpha))*(9*alpha*F/(10*np.pi))**(1/3)*10**(-1/3),'Q',np.pi*(6*alpha/5*10)**2*(5/(6*alpha))*(9*alpha*F/(10*np.pi))**(1/3)*10**(-1/3))
