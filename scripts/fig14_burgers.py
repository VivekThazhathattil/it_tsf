from figstyle import *
rng=np.random.default_rng(3)
nu=3e-3;N=4096;x=2*np.pi*np.arange(N)/N;K=np.fft.rfftfreq(N,1/N)
def solve(N,nu,u0h,T,dt,kmax,C=0.0,D=0.0):
    k=np.fft.rfftfreq(N,1/N);mask=k<=kmax
    def rhs(uh):
        uh=uh*mask;u=np.fft.irfft(uh,N);ux=np.fft.irfft(1j*k*uh,N)
        return (-1j*k*np.fft.rfft(0.5*u*u)+1j*k*np.fft.rfft(C*D*D*np.abs(ux)*ux)-nu*k*k*uh)*mask
    uh=u0h*mask;t=0
    while t<T-1e-12:
        h=min(dt,T-t);a=rhs(uh);b=rhs(uh+h/2*a);c=rhs(uh+h/2*b);d=rhs(uh+h*c);uh=uh+h/6*(a+2*b+2*c+d);t+=h
    return uh
ph=rng.uniform(0,2*np.pi,65)
u0=sum(k**-0.5*np.cos(k*x+ph[k]) for k in range(1,65));u0/=np.sqrt(np.mean(u0**2));u0h=np.fft.rfft(u0)
T=1.0;uh=solve(N,nu,u0h,T,2e-4,N//3)
kc=42;Nl=128;Dl=np.pi/kc;Cs=0.1
def les(C):
    return solve(Nl,nu,(u0h[:Nl//2+1]*Nl/N),T,2e-3,kc,C,Dl)
spec=lambda h,n:2*np.abs(h/n)**2
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ks=np.arange(1,Nl//2+1)
ax[0].loglog(K[1:1500],spec(uh,N)[1:1500],'k-',label='DNS')
ul0=les(0.0);ul1=les(Cs)
ax[0].loglog(ks[:kc],spec(ul0,Nl)[1:kc+1],'b--',label='LES, no model')
ax[0].loglog(ks[:kc],spec(ul1,Nl)[1:kc+1],'r-',label=r'LES, Smagorinsky')
ax[0].axvline(kc,color='gray',ls=':',lw=0.8);ax[0].text(kc*1.08,1e-9,r'$\kappa_c$',color='gray')
kk=np.array([3,30]);ax[0].loglog(kk,0.9*kk**-2.,'k:',lw=0.8);ax[0].text(5,2.2e-3,r'$\kappa^{-2}$')
ax[0].set_xlabel(r'$\kappa$');ax[0].set_ylabel(r'$E(\kappa)$');ax[0].set_xlim(1,1500);ax[0].set_ylim(1e-12,1);ax[0].legend(loc='lower left')
xl=2*np.pi*np.arange(Nl)/Nl
sel=(x>3.1)&(x<4.9)
ax[1].plot(x[sel],np.fft.irfft(uh*(K<=kc),N)[sel],'k-',label='truncated DNS')
ax[1].plot(xl[(xl>3.1)&(xl<4.9)],np.fft.irfft(ul0,Nl)[(xl>3.1)&(xl<4.9)],'b--',label='no model')
ax[1].plot(xl[(xl>3.1)&(xl<4.9)],np.fft.irfft(ul1,Nl)[(xl>3.1)&(xl<4.9)],'r-',label='Smagorinsky')
ax[1].set_xlabel(r'$x$');ax[1].set_ylabel(r'$\bar u$');ax[1].legend(loc='upper right',fontsize=8)
ax[1].set_xlim(3.1,4.9)
fig.tight_layout();save(fig,'ch14_burgers_les',params=dict(nu=nu,N=N,Nles=Nl,kc=kc,Cs=Cs,T=T))
E0,E1=spec(ul0,Nl)[kc-6:kc+1].mean(),spec(ul1,Nl)[kc-6:kc+1].mean();Ed=spec(uh,N)[kc-6:kc+1].mean()
print('near-cutoff E: DNS %.3g nomodel %.3g smag %.3g'%(Ed,E0,E1))
print('dissipation resolved (nu k^2 E) DNS vs LES check, total energies',np.sum(spec(uh,N)[1:])/2,np.sum(spec(ul0,Nl)[1:])/2,np.sum(spec(ul1,Nl)[1:])/2)
# ---------- a priori ----------
D=0.15;filt=lambda f,w:np.fft.irfft(np.fft.rfft(f)*np.exp(-K**2*w**2/24),N)
der=lambda f:np.fft.irfft(1j*K*np.fft.rfft(f),N)
u=np.fft.irfft(uh,N);ub=filt(u,D);ubx=der(ub)
tau=0.5*(filt(u*u,D)-ub**2)
Cc=0.17
t_smag=-(Cc*D)**2*np.abs(ubx)*ubx
t_grad=D**2/24*ubx**2
uh_=filt(ub,D);t_bard=0.5*(filt(ub*ub,D)-uh_**2)
def adm(n):
    Gh=np.exp(-K**2*D**2/24);Q=sum((1-Gh)**m for m in range(n+1))
    us=np.fft.irfft(np.fft.rfft(ub)*Q,N);return 0.5*(filt(us*us,D)-ub**2)
t_adm=adm(3)
# dynamic procedure (global), test filter 2D
Dh=2*D;uhat=filt(ub,Dh)
Lij=0.5*(filt(ub*ub,Dh)-uhat**2)
M=-Dh**2*np.abs(der(uhat))*der(uhat)+D**2*filt(np.abs(ubx)*ubx,Dh)
Cdyn=np.mean(Lij*M)/np.mean(M*M)
t_dyn=-Cdyn*D**2*np.abs(ubx)*ubx
cc=lambda a:np.corrcoef(der(a),der(tau))[0,1]
cc0=lambda a:np.corrcoef(a,tau)[0,1]
names=['Smag.','dyn.\nSmag.','gradient','Bardina','ADM\n(N=3)']
mods=[t_smag,t_dyn,t_grad,t_bard,t_adm]
cors=[cc(m) for m in mods]
print('corr tau itself',[round(cc0(m),3) for m in mods]);print('Cdyn',Cdyn,'Cs_dyn',np.sqrt(abs(Cdyn)),'corr',dict(zip(names,np.round(cors,3))))
Pi=lambda t:-t*ubx
print('mean Pi exact %.4g'%Pi(tau).mean(),[ '%.4g'%Pi(m).mean() for m in mods],'backscatter fraction exact',np.mean(Pi(tau)<0),'smag',np.mean(Pi(t_smag)<0))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9),gridspec_kw=dict(width_ratios=[1.6,1]))
s=(x>3.1)&(x<4.9)
ax[0].plot(x[s],tau[s],'k-',label='exact')
ax[0].plot(x[s],t_dyn[s],'b-.',label='dyn. Smagorinsky')
ax[0].plot(x[s],t_grad[s],'r--',label='gradient')
ax[0].plot(x[s],t_adm[s],'c:',lw=1.8,label='ADM ($N=3$)')
ax[0].set_xlabel(r'$x$');ax[0].set_ylabel(r'$\tau$');ax[0].set_xlim(3.1,4.9);ax[0].legend(loc='upper right',fontsize=8)
rat=[Pi(m).mean()/Pi(tau).mean() for m in mods]
ax[1].bar(range(5),rat,color=['b','b','r','m','c'],edgecolor='k',lw=0.6);ax[1].set_xticks(range(5));ax[1].set_xticklabels(names,fontsize=6.8)
ax[1].set_ylabel(r'$\langle\Pi_{\rm model}\rangle/\langle\Pi\rangle$');ax[1].axhline(1,color='k',ls='--',lw=0.8);ax[1].set_ylim(0,1.7)
fig.tight_layout();save(fig,'ch14_apriori',params=dict(Delta=D,Cs=Cc,Cdyn=Cdyn,ratio=dict(zip(['smag','dyn','grad','bard','adm'],rat)),corr=dict(zip(['smag','dyn','grad','bard','adm'],cors))))
