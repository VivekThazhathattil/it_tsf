"""Taylor single-particle dispersion (Ornstein-Uhlenbeck) and Richardson pair dispersion (diffusion in separation space) (ch29)."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.special import gamma
rng=np.random.default_rng(11)
# --- Taylor: OU velocity, sigma=1, T_L=1
npart=40000; dt=0.01; T=20; n=int(T/dt); TL=1.; a=np.exp(-dt/TL); v=rng.standard_normal(npart); x=np.zeros(npart); ts=[];msd=[];vac=[]; v0=v.copy()
for i in range(n):
    x+=v*dt+0.0; v=a*v+np.sqrt(1-a*a)*rng.standard_normal(npart)
    if i%10==9: ts.append((i+1)*dt); msd.append(np.mean(x**2)); vac.append(np.mean(v*v0))
ts=np.array(ts); msd=np.array(msd); th=2*TL*(ts-TL*(1-np.exp(-ts/TL)))
print('Taylor: max rel err',np.max(abs(msd-th)/th),' msd/t at t=20',msd[-1]/ts[-1],'expect 2 T_L sigma^2 =2')
# --- Richardson: dr=(K'+2K/r)dt+sqrt(2K)dW, K=k0 eps^{1/3} r^{4/3}
k0=1.; epsr=1.; r0=0.01; M=20000; dt=2e-3; r=np.full(M,r0); t=0.; Tmax=6.; rec=[];tl=[]
K=lambda r:k0*epsr**(1/3)*r**(4/3); dK=lambda r:(4/3)*k0*epsr**(1/3)*r**(1/3)
steps=int(Tmax/dt)
for i in range(steps):
    r=r+(dK(r)+2*K(r)/r)*dt+np.sqrt(2*K(r)*dt)*rng.standard_normal(M); r=np.abs(r)
    if i%50==49: tl.append((i+1)*dt); rec.append((np.mean(r**2),r.copy() if (i+1)*dt in (1.0,3.0,6.0) or abs((i+1)*dt-3)<1e-9 else None))
tl=np.array(tl); m2=np.array([a for a,_ in rec]); g=7.85*k0**3
# theory for self-similar solution: <r^2> = Gamma(15/2)/Gamma(9/2) (4 k0 /9)^3 eps t^3
gth=gamma(7.5)/gamma(4.5)*(4*k0/9)**3; print('g_theory',gth,'(= 7.85 k0^3?)',g)
fig,ax=plt.subplots(1,3,figsize=(12.6,3.4))
ax[0].loglog(ts,msd,'k',label='simulation');ax[0].loglog(ts,ts**2,'r--',label='$t^2$ (ballistic)');ax[0].loglog(ts,2*TL*ts,'b-.',label='$2\\sigma^2T_Lt$ (diffusive)');ax[0].loglog(ts,th,'c:',lw=2,label='exact OU')
ax[0].set_xlabel('$t/T_L$');ax[0].set_ylabel(r'$\langle x^2\rangle/(\sigma^2T_L^2)$');ax[0].legend(fontsize=8);ax[0].text(.03,.9,'(a)',transform=ax[0].transAxes)
ax[1].loglog(tl,m2,'k',label='simulation');ax[1].loglog(tl,gth*epsr*tl**3,'r--',label=r'$g\,\varepsilon t^3$, $g=%.2f\,k_0^3$'%gth);ax[1].loglog(tl,r0**2+0*tl,'0.6',lw=.8)
ax[1].set_xlabel(r'$t$ (units of $k_0^{-3/2}\varepsilon^{-1/3}\ell^{2/3}$ time)');ax[1].set_ylabel(r'$\langle r^2\rangle$');ax[1].legend();ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
ax[1].set_xlabel('$t$ (code units)')
# PDF of r at t=6 vs theory p(r) ∝ r^2 exp(-9 r^{2/3}/(4 k0 eps^{1/3} t))
rf=[b for a,b in rec if b is not None][-1]; tt=6.0
hh,be=np.histogram(rf,bins=np.linspace(0,80,81),density=True); bc=0.5*(be[1:]+be[:-1])
pr=bc**2*np.exp(-9*bc**(2/3)/(4*k0*tt)); pr/=np.trapz(pr,bc)
ax[2].plot(bc,hh,'ko',ms=3,label='simulation, $t=6$');ax[2].plot(bc,pr,'r--',label=r'$\propto r^2\exp[-9r^{2/3}/(4k_0\varepsilon^{1/3}t)]$')
ax[2].set_xlabel('$r$');ax[2].set_ylabel('PDF of pair separation');ax[2].legend(fontsize=8);ax[2].text(.7,.5,'(c)',transform=ax[2].transAxes)
fs.save(fig,'ch29_lagrangian',params=dict(TL=TL,sigma=1,k0=k0,r0=r0,pairs=M,particles=npart))
print('m2/t^3 at t=3,6',m2[np.argmin(abs(tl-3))]/27,m2[-1]/216, 'rms r at t=6',np.sqrt(m2[-1]))
