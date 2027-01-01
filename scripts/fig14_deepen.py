from figstyle import *
from scipy.integrate import cumulative_trapezoid as ct
exec(open('fig14_spectrum.py').read().split('fig,ax=')[0].split('from scipy')[1].split('\n',1)[1])  # pope(), spectrum()
rng=np.random.default_rng(3)
N=1024;x=np.linspace(0,2*np.pi,N,endpoint=False);kk=np.fft.rfftfreq(N,1/N)
def sig(kmax=120):
    amp=np.where(kk>0,np.maximum(kk,1)**(-5/6.)*np.exp(-(kk/kmax)**2),0);ph=rng.uniform(0,2*np.pi,kk.size)
    u=np.fft.irfft(amp*np.exp(1j*ph)*N/2,N);return u/u.std()
u=sig();kw=np.fft.rfftfreq(N,1/N)
def gauss(f,D): return np.fft.irfft(np.fft.rfft(f)*np.exp(-kw**2*D**2/24),N)
def tophat(f,D): a=kw*D/2;G=np.where(a==0,1,np.sin(a)/np.where(a==0,1,a));return np.fft.irfft(np.fft.rfft(f)*G,N)
# A: split
D=0.5;ub=tophat(u,D);up=u-ub;ubb=tophat(ub,D)
fig,ax=plt.subplots(2,1,figsize=(6.2,4.2),sharex=True)
ax[0].plot(x,u,'k-',lw=0.8,label=r'$u$');ax[0].plot(x,ub,'r--',label=r'$\overline{u}$');ax[0].plot(x,ubb,'b-.',lw=1.0,label=r'$\overline{\overline{u}}$');ax[0].set_ylabel('velocity (arb. units)');ax[0].legend(ncol=3,loc='lower center',bbox_to_anchor=(0.5,1.0))
ax[1].plot(x,up,'k-',lw=0.8,label=r"$u'=u-\overline{u}$");ax[1].plot(x,tophat(up,D),'r--',label=r"$\overline{u'}\neq0$");ax[1].set_ylabel('velocity (arb. units)');ax[1].set_xlabel(r'$x$');ax[1].legend(ncol=2,loc='lower center',bbox_to_anchor=(0.5,1.0))
fig.tight_layout();save(fig,'ch14_split',params=dict(Delta=D,filter='top-hat',N=N,seed=3,note='synthetic random-phase k^-5/3 signal, not data'))
print('A: rms u',u.std(),'rms ub',ub.std(),"rms u'",up.std(),"rms ubar-ubb",(ub-ubb).std())
# B: commutation
D=0.6;ub=gauss(u,D);f2=gauss(u**2,D)/2;tau=f2-ub**2/2
fig,ax=plt.subplots(2,1,figsize=(6.2,4.2),sharex=True)
ax[0].plot(x,u,'k-',lw=0.8,label=r'$u$');ax[0].plot(x,ub,'r--',label=r'$\overline{u}$');ax[0].set_ylabel('velocity (arb. units)');ax[0].legend(ncol=2,loc='lower center',bbox_to_anchor=(0.5,1.0))
ax[1].plot(x,f2,'k-',label=r'$\overline{u^2}/2$');ax[1].plot(x,ub**2/2,'r--',label=r'$\overline{u}^{2}/2$');ax[1].plot(x,tau,'b-.',label=r'$\tau=(\overline{u^2}-\overline{u}^{2})/2$')
ax[1].set_xlabel(r'$x$');ax[1].set_ylabel('(arb. units)$^2$');ax[1].legend(ncol=3,loc='lower center',bbox_to_anchor=(0.5,1.0),fontsize=8)
fig.tight_layout();save(fig,'ch14_commute',params=dict(Delta=D,filter='Gaussian',seed=3,note='synthetic signal'))
print('B: min tau',tau.min(),'max',tau.max(),'mean',tau.mean())
# C: spectra regimes
ReL=1e5;k,E,L,eta=spectrum(ReL);nu=eta**(4/3)
kf=np.logspace(-3,np.log10(10/eta),40000);Ef=pope(kf,L,eta);Dk=2*nu*kf**2*Ef
cumE=ct(Ef,kf,initial=0);cumD=ct(Dk,kf,initial=0)
kc=35.0;i=np.searchsorted(kf,kc)
print('C: eta',eta,'nu',nu,'total TKE',cumE[-1],'eps check',cumD[-1],'resolved TKE frac at kc=35',cumE[i]/cumE[-1],'dissipation frac above kc',1-cumD[i]/cumD[-1],'peak of Dk at k*eta',kf[np.argmax(kf*Dk)]*eta)
for kcc in [35,100,300]: j=np.searchsorted(kf,kcc);print(' kc',kcc,'diss resolved frac',cumD[j]/cumD[-1],'kc*eta',kcc*eta)
fig,ax=plt.subplots(1,2,figsize=(6.8,3.0))
ax[0].loglog(kf,Ef,'k-');ax[0].axvline(kc,color='r',ls='--',label=r'$\kappa_cL=35$ (LES)');ax[0].axvline(1/eta,color='b',ls='-.',label=r'$\kappa=1/\eta$ (DNS)');ax[0].legend(loc='upper right',fontsize=8)
ax[0].set_ylim(1e-10,1e3);ax[0].set_xlim(1e-2,2e4);ax[0].set_xlabel(r'$\kappa L$');ax[0].set_ylabel(r'$E(\kappa)/(\varepsilon^{2/3}L^{5/3})$')
ax[1].semilogx(kf,kf*Dk,'k-');ax[1].axvline(kc,color='r',ls='--');ax[1].axvline(1/eta,color='b',ls='-.')
ax[1].set_xlim(1e-2,2e4);ax[1].set_xlabel(r'$\kappa L$');ax[1].set_ylabel(r'$\kappa\,\cdot\,2\nu\kappa^2E/(\varepsilon)$')
fig.tight_layout();save(fig,'ch14_spectra_regimes',params=dict(ReL=ReL,kcL=kc,model='Pope model spectrum',nu_over=r'eta^(4/3)'))
# D: nu_T / nu vs Delta
nu=1.5e-5;Dl=np.logspace(-4,0,200)
fig,ax=plt.subplots(figsize=(5.2,3.2))
for eps,ls,c in [(0.1,'--','b'),(1,'-','k'),(10,'-.','r')]:
    ax.loglog(Dl,0.097*eps**(1/3)*Dl**(4/3)/nu,color=c,ls=ls,label=r'$\varepsilon=%g$ m$^2$/s$^3$'%eps)
    et=(nu**3/eps)**0.25;ax.plot(et,0.097*eps**(1/3)*et**(4/3)/nu,'o',color=c,ms=4)
ax.axhline(1,color='gray',ls=':');ax.set_xlabel(r'filter width $\Delta$ (m)');ax.set_ylabel(r'$\nu_T/\nu$');ax.legend(loc='upper left')
fig.tight_layout();save(fig,'ch14_nut_delta',params=dict(nu=nu,formula='nu_T=0.097 eps^(1/3) Delta^(4/3)'))
print('D: eta eps=1',nu**0.75,'nuT/nu at 1cm',0.097*0.01**(4/3)/nu,'at 10cm',0.097*0.1**(4/3)/nu)
# E: Germano
fig,ax=plt.subplots(1,2,figsize=(6.8,3.0))
kD=np.logspace(-1,1.3,300);ax[0].semilogx(kD,np.exp(-kD**2/24),'r-',label=r'grid filter $\hat G(k\Delta)$');ax[0].semilogx(kD,np.exp(-kD**2*4/24),'b--',label=r'test filter, width $2\Delta$')
ax[0].set_xlabel(r'$k\Delta$');ax[0].set_ylabel('transfer function');ax[0].legend(loc='lower left',fontsize=8)
kappa=np.logspace(-1,1.7,300);Es=kappa**(-5/3);kc=10.0
ax[1].loglog(kappa,Es,'k-');ax[1].axvline(kc,color='r',ls='--');ax[1].axvline(kc/2,color='b',ls='-.')
m=(kappa>=kc/2)&(kappa<=kc);ax[1].fill_between(kappa[m],Es[m],1e-4,color='g',alpha=0.25);ax[1].fill_between(kappa[kappa>=kc],Es[kappa>=kc],1e-4,color='r',alpha=0.12)
ax[1].text(kc/2*1.02,2e-4*1.3,r'$L_{ij}$',color='g',fontsize=9);ax[1].text(kc*1.5,2e-4*1.3,r'$\tau_{ij}$',color='r',fontsize=9)
ax[1].text(kc*1.05,1.2,r'$\kappa_c$',color='r');ax[1].text(kc/2*0.95,1.2,r'$\kappa_c/2$',color='b',ha='right')
ax[1].set_ylim(1e-4,3);ax[1].set_xlabel(r'$\kappa$');ax[1].set_ylabel(r'$E(\kappa)$ (arb. units)')
fig.tight_layout();save(fig,'ch14_germano',params=dict(kc=kc,note='schematic -5/3 spectrum'))
# F: streaks
z=np.linspace(0,300,1500,endpoint=False);dz=z[1]-z[0];kz=np.fft.rfftfreq(z.size,dz)*2*np.pi
def gz(f,D): return np.fft.irfft(np.fft.rfft(f)*np.exp(-kz**2*D**2/24),z.size)
us=3*np.cos(2*np.pi*z/100)+0.6*np.cos(2*np.pi*z/40+1)+0.4*np.cos(2*np.pi*z/15+2)+0.25*np.cos(2*np.pi*z/7+0.5)
fig,ax=plt.subplots(figsize=(6.2,3.0))
ax.plot(z,us,'k-',lw=0.8,label=r'unfiltered');ax.plot(z,gz(us,25),'r--',label=r'$\Delta_z^+=25$');ax.plot(z,gz(us,100),'b-.',label=r'$\Delta_z^+=100$')
ax.set_xlabel(r'$z^+$');ax.set_ylabel(r"$u^+-U^+$ (illustrative)");ax.legend(ncol=3,loc='lower center',bbox_to_anchor=(0.5,1.0),fontsize=8);ax.set_ylim(-5.5,6.5)
fig.tight_layout();save(fig,'ch14_streak_filter',params=dict(note='synthetic streak profile, not data'))
for D_ in (25,100):print('F: Delta',D_,'kept fraction of 100-wavelength mode',np.exp(-(2*np.pi/100*D_)**2/24))
# G: modified wavenumber
th=np.linspace(0,np.pi,300);fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(th,th,'k-',label='exact (spectral)');ax.plot(th,np.sin(th),'r--',label='2nd-order central');ax.plot(th,4/3*np.sin(th)-np.sin(2*th)/6,'b-.',label='4th-order central')
ax.set_xlabel(r'$kh$');ax.set_ylabel(r"modified wavenumber $k'h$");ax.legend(loc='upper left');ax.set_xlim(0,np.pi);ax.set_ylim(0,3.2)
for t in (np.pi/4,np.pi/2):print('G: kh',t,'ratio2',np.sin(t)/t,'ratio4',(4/3*np.sin(t)-np.sin(2*t)/6)/t)
fig.tight_layout();save(fig,'ch14_modwave',params=dict(schemes='central FD 2nd/4th order'))
