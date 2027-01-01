"""Decay of HIT (Saffman/Batchelor invariants) and Wiener-Khinchin demonstration on a synthetic probe signal (ch29)."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.signal import welch
# ---------- decay
Ceps=0.5
def run(s):  # u^2 L^{s+1}=I ; k=3u2/2 ; dk/dt=-eps ; eps=Ceps*u^3/L
    I=1.0
    def rhs(t,y):
        u2=y[0]; L=(I/u2)**(1/(s+1)); return [-(2/3)*Ceps*u2**1.5/L]
    sol=solve_ivp(rhs,[0,1e6],[1.0],rtol=1e-10,atol=1e-14,dense_output=True); t=np.logspace(0,5.5,200)
    u2=sol.sol(t)[0]; return t,u2,(I/u2)**(1/(s+1))
fig,ax=plt.subplots(1,3,figsize=(12.6,3.5))
for s,ls,c,name in ((2,'-','k','Saffman ($s=2$)'),(4,'--','r','Batchelor ($s=4$)')):
    t,u2,L=run(s); sl=np.polyfit(np.log(t[120:]),np.log(u2[120:]),1)[0]; sL=np.polyfit(np.log(t[120:]),np.log(L[120:]),1)[0]
    print('s',s,'late-time slope of u2',sl,'(theory',-2*(s+1)/(s+3),') slope of L',sL,'(theory',2/(s+3),')')
    ax[2].loglog(t,u2,color=c,ls=ls,label=name+r': $\langle u^2\rangle\propto t^{-%.2f}$'%(2*(s+1)/(s+3)))
    for ax_i,tt in zip(range(2),(None,None)): pass
    a=ax[0] if s==2 else ax[1]
    kk=np.logspace(-2.5,1.5,400)
    for T,cc in zip((1e1,1e2,1e3,1e4),('k','r','b','c')):
        i=np.argmin(abs(t-T)); Li=L[i]; u2i=u2[i]; x=kk*Li; F=x**s*np.exp(-s*x**2/2); F=F/np.trapz(F,x)  # normalised shape
        a.loglog(kk,u2i*Li*F*(3/2)*0+ (3/2)*u2i*Li*F,color=cc,label='$t=10^{%d}$'%np.log10(T))
    a.set_xlabel('$k$');a.set_ylabel('$E(k,t)$');a.set_xlim(1e-2,30);a.set_title('') ;a.legend(fontsize=7,loc='lower right')
    a.text(.03,.9,['(a) Saffman','(b) Batchelor'][s//2-1],transform=a.transAxes)
ax[2].set_xlabel('$t$ (arbitrary units)');ax[2].set_ylabel(r'$\langle u^2\rangle$');ax[2].legend(fontsize=8);ax[2].text(.03,.07,'(c)',transform=ax[2].transAxes)
for a in ax[:2]: a.set_ylim(1e-8,3)
fs.save(fig,'ch29_decay',params=dict(Ceps=Ceps))
# ---------- Wiener-Khinchin
rng=np.random.default_rng(3); fsamp=20000.; dt=1/fsamp; n=2**19; T=2e-3; up=0.5; Ubar=10.
a=np.exp(-dt/T); w=rng.standard_normal(n); u=np.empty(n); u[0]=up*rng.standard_normal()
for i in range(1,n): u[i]=a*u[i-1]+np.sqrt(1-a*a)*up*w[i]
lag=np.arange(0,400); Rd=np.array([np.mean(u[:n-l]*u[l:]) for l in lag])/u.var()
F=np.fft.rfft(u-u.mean(),2*n); Rw=np.fft.irfft(abs(F)**2)[:400]/np.arange(n,n-400,-1); Rw/=Rw[0]
print('var',u.var(),'up^2',up**2,'integral time scale from R: ',np.trapz(Rd,lag*dt),' (T=',T,')  L=U*T_int=',Ubar*np.trapz(Rd,lag*dt))
f,Pw=welch(u,fsamp,nperseg=4096); Pa=4*up**2*T/(1+(2*np.pi*f*T)**2)
f1,Pp=welch(u[:4096],fsamp,nperseg=4096)
fig,ax=plt.subplots(1,2,figsize=(9.6,3.5))
tau=lag*dt*1e3; ax[0].plot(tau,Rd,'k',label='time average, direct');ax[0].plot(tau,Rw,'r--',label='inverse FFT of $|\\hat u|^2$');ax[0].plot(tau,np.exp(-lag*dt/T),'b:',lw=2,label=r'$e^{-\tau/T}$ (exact)')
ax[0].set_xlabel(r'$\tau$ (ms)');ax[0].set_ylabel(r'$R(\tau)/R(0)$');ax[0].legend();ax[0].text(.6,.45,'(a)',transform=ax[0].transAxes)
ax[1].loglog(f1[1:],Pp[1:],color='0.6',lw=.6,label='single 0.2 s record');ax[1].loglog(f[1:],Pw[1:],'k',label='Welch average, 26 s');ax[1].loglog(f[1:],Pa[1:],'r--',label=r'$4\sigma^2T/[1+(2\pi fT)^2]$')
ax[1].set_xlabel('$f$ (Hz)');ax[1].set_ylabel(r'$S(f)$ (m$^2$s$^{-2}$Hz$^{-1}$)');ax[1].legend(fontsize=8,loc='lower left');ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
fs.save(fig,'ch29_wk',params=dict(fs=fsamp,n=n,T=T,up=up))
