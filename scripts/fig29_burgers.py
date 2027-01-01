"""1D Burgers turbulence (pseudo-spectral) + aliasing demo for ch29."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
def sim(N,nu,T,dt,dealias=True,seed=0,snaps=(),sig=0.0,avg_after=None,navg=0):
    x=2*np.pi*np.arange(N)/N; k=np.fft.rfftfreq(N,1./N)
    rng=np.random.default_rng(seed); ph=np.exp(2j*np.pi*rng.random(len(k))); kk=np.maximum(k,1)
    uh=ph*kk**(1)*np.exp(-(kk/5.)**2)*(k>0); u=np.fft.irfft(uh,N); u*=1.0/np.sqrt((u**2).mean()); uh=np.fft.rfft(u)
    mask=(k<N/3.) if dealias else np.ones(len(k),bool)
    def nl(uh): u=np.fft.irfft(uh,N); return -0.5j*k*np.fft.rfft(u*u)*mask
    E=np.exp(-nu*k**2*dt/2); out={0.0:uh.copy()}; t=0.; n=int(round(T/dt)); acc=[]; fm=(k>=1)&(k<=2)
    for i in range(n):
        a=nl(uh); b=nl(E*(uh+dt/2*a)); c=nl(E*uh+dt/2*b); d=nl(E**2*uh+dt*E*c)
        uh=E**2*uh+dt/6*(E**2*a+2*E*(b+c)+d); t+=dt
        if sig>0: uh=uh+sig*np.sqrt(dt)*fm*(rng.standard_normal(len(k))+1j*rng.standard_normal(len(k)))
        if avg_after is not None and t>avg_after and i%500==0: acc.append(uh.copy())
        for s in snaps:
            if abs(t-s)<dt/2: out[s]=uh.copy()
    out['acc']=acc; return x,k,uh,out
def spec(uh,N): return abs(uh)**2/N**2  # one-sided
if __name__=='__main__':
    N=8192; nu=1e-3; x,k,uh,sn=sim(N,nu,24.0,2e-4,sig=0.6,avg_after=6.0,snaps=(24.0,),seed=2)
    acc=sn['acc']; print('nacc',len(acc))
    u=np.fft.irfft(uh,N); Eavg=np.mean([spec(a,N) for a in acc],axis=0)
    epsl=[nu*np.mean(np.fft.irfft(1j*k*a,N)**2) for a in acc]; eps=np.mean(epsl); urms=np.sqrt(np.mean([np.mean(np.fft.irfft(a,N)**2) for a in acc]))
    rs=np.unique(np.logspace(0,np.log10(N/2),50).astype(int)); S3=np.zeros(len(rs)); S2=np.zeros(len(rs))
    for a in acc:
        v=np.fft.irfft(a,N)
        for q,m in enumerate(rs): d=np.roll(v,-m)-v; S3[q]+=(d**3).mean()/len(acc); S2[q]+=(d**2).mean()/len(acc)
    r=rs*2*np.pi/N; print('eps',eps,'urms',urms,'S3/(eps r):',[(round(a,3),round(b,2)) for a,b in zip(r[::5],(S3/(eps*r))[::5])])
    print('S2/(eps r)^(2/3)?? no: Burgers S2 ~ r : S2/r',(S2/r)[::8][:6])
    fig,ax=plt.subplots(1,3,figsize=(12.6,3.3))
    ax[0].plot(x,u,'k');ax[0].set_xlabel('$x$');ax[0].set_ylabel('$u$');ax[0].text(.03,.05,'(a)',transform=ax[0].transAxes)
    ax[1].loglog(k[1:],Eavg[1:],'k');kk=np.logspace(0.9,2.2,20);ax[1].loglog(kk,Eavg[8]*(k[8]/kk)**2 if False else np.interp(10,k,Eavg)*(10/kk)**2,'r--',label='$k^{-2}$')
    ax[1].set_xlim(1,3000);ax[1].set_ylim(1e-14,1);ax[1].set_xlabel('$k$');ax[1].set_ylabel('$E(k)$');ax[1].legend();ax[1].text(.03,.05,'(b)',transform=ax[1].transAxes)
    ax[2].semilogx(r,S3/(eps*r),'k',label=r'$S_3/(\varepsilon r)$');ax[2].axhline(-12,color='r',ls='--',label='$-12$')
    ax[2].set_xlabel('$r$');ax[2].set_ylabel(r'$\langle(\delta u)^3\rangle/(\varepsilon r)$');ax[2].legend(loc='lower right');ax[2].text(.03,.05,'(c)',transform=ax[2].transAxes)
    fs.save(fig,'ch29_burgers',params=dict(N=N,nu=nu,T=24,avg_after=6,forcing='white-in-time on k=1,2',scheme='pseudo-spectral integrating-factor RK4, 2/3 dealiasing'))
    # aliasing demo
    N2=96; nu2=4e-3; ref=sim(4096,nu2,1.5,4e-4)[2]; xr=np.fft.irfft(ref,4096)
    fig,ax=plt.subplots(1,2,figsize=(9.2,3.3))
    kr=np.fft.rfftfreq(4096,1./4096); ax[1].loglog(kr[1:],spec(ref,4096)[1:],'0.6',lw=.8,label='reference $N=4096$')
    for dl,c,ls,lab in ((True,'k','-','$N=96$, 2/3 rule'),(False,'r','--','$N=96$, no dealiasing')):
        try:
            x2,k2,uh2,_=sim(N2,nu2,1.5,2e-3,dealias=dl); ok=np.all(np.isfinite(uh2))
            if ok: ax[0].plot(x2,np.fft.irfft(uh2,N2),color=c,ls=ls,label=lab); ax[1].loglog(k2[1:],spec(uh2,N2)[1:],color=c,ls=ls,label=lab); print(lab,'E(k=N/2)',spec(uh2,N2)[-1],'max',abs(np.fft.irfft(uh2,N2)).max())
            else: print(lab,'blew up')
        except Exception as e: print(lab,e)
    ax[0].plot(np.linspace(0,2*np.pi,4096,endpoint=False),xr,color='0.6',lw=.8,label='reference');ax[0].set_xlabel('$x$');ax[0].set_ylabel('$u$');ax[0].legend();ax[0].text(.03,.05,'(a)',transform=ax[0].transAxes)
    ax[1].set_xlabel('$k$');ax[1].set_ylabel('$E(k)$');ax[1].set_xlim(1,2000);ax[1].set_ylim(1e-14,1);ax[1].legend(loc='lower left');ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
    fs.save(fig,'ch29_alias',params=dict(N=N2,nu=nu2,T=1.5))
