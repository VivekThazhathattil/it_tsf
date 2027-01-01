from figstyle import *
# viscous Burgers u_t+u u_x=nu u_xx, u0=sin x, pseudo-spectral (2/3 rule) + integrating-factor RK4
N=4096;nu=2e-3;x=2*np.pi*np.arange(N)/N;kk=np.fft.fftfreq(N,1/N);mask=np.abs(kk)<N/3
L=-nu*kk**2;dt=2e-4;uh=np.fft.fft(np.sin(x))
def nl(uh):
    u=np.fft.ifft(uh).real;return -np.fft.fft(0.5*u*u)*1j*kk*mask
def step(uh):
    E=np.exp(L*dt/2);E2=E*E
    a=dt*nl(uh);b=dt*nl(E*(uh+a/2));c=dt*nl(E*uh+b/2);d=dt*nl(E2*uh+E*c)
    return E2*uh+(E2*a+2*E*(b+c)+d)/6
snap={};T=[0.5,1.2,2.0,4.0];t=0;E0=np.sum(abs(uh)**2)
out=[];ts=[]
for i in range(int(4.0/dt)+1):
    if any(abs(t-s)<dt/2 for s in T): snap[min(T,key=lambda s:abs(s-t))]=uh.copy()
    if i%50==0: ts.append(t);out.append(nu*np.sum(kk**2*abs(uh/N)**2)*1.0)
    uh=step(uh);t+=dt
fig,ax=plt.subplots(1,3,figsize=(7.4,2.6))
cols=list(C.values())
for i,s in enumerate(T):
    ax[0].plot(x,np.fft.ifft(snap[s]).real,color=cols[i],ls=LS[i],label=r'$t=%.1f$'%s)
    E=np.abs(snap[s][1:N//2]/N)**2*0.5*1e0
    ax[1].loglog(kk[1:N//2],E,color=cols[i],ls=LS[i])
ax[0].set_xlabel(r'$x$');ax[0].set_ylabel(r'$u$');ax[0].set_xlim(0,2*np.pi);ax[0].set_xticks([0,np.pi,2*np.pi]);ax[0].set_xticklabels(['0.00','3.14','6.28']);ax[0].legend(fontsize=7,loc='upper right')
kr=np.array([3,100]);ax[1].loglog(kr,0.5*kr**-2.,'k:',lw=1);ax[1].text(8,0.02,r'$\kappa^{-2}$',fontsize=9)
ax[1].set_xlabel(r'$\kappa$');ax[1].set_ylabel(r'$E(\kappa)$');ax[1].set_xlim(1,1e3);ax[1].set_ylim(1e-16,1)
ax[2].plot(ts,out,'r-');ax[2].set_xlabel(r'$t$');ax[2].set_ylabel(r'$\varepsilon=2\nu\sum \kappa^2E$');ax[2].set_xlim(0,4);ax[2].set_ylim(0,0.12)
fig.tight_layout();save(fig,'ch13_burgers_viscous',params=dict(N=N,nu=nu,dt=dt,snap_times=T))
print('peak eps',max(out),ts[int(np.argmax(out))])
