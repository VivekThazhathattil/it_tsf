"""Round-5 figures for ch32: (a) spectral leakage, (b) Welch confidence intervals, (c) phase averaging, (d) compressed sensing."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, sys, time
from scipy import signal, stats, fft as sfft
def gauss_psd_signal(N,fs_,S,rng):
    f=np.fft.rfftfreq(N,1/fs_); X=(rng.standard_normal(len(f))+1j*rng.standard_normal(len(f))); amp=np.sqrt(S(f)*fs_*N/4.); amp[0]=0; X*=amp; return np.fft.irfft(X,N)
def fig_leak():
    rng=np.random.default_rng(1); fs_=256.; S=lambda f: (1+f**2)**(-5/6.)*np.exp(-(f/25.)**2)   # one-sided PSD
    n=4096; M=300; N=n*M; x=gauss_psd_signal(N,fs_,lambda f: np.where(f==0,0,S(f)),rng); print('variance',x.var(),'integral of S',np.trapezoid(S(np.linspace(0,128,100001)),np.linspace(0,128,100001)))
    seg=x.reshape(M,n); f=np.fft.rfftfreq(n,1/fs_)
    def avg(w):
        W=np.sum(w**2); P=np.mean(abs(np.fft.rfft(seg*w,axis=1))**2,0)*2/(fs_*W); return P
    Pr=avg(np.ones(n)); Ph=avg(np.hanning(n)); St=S(f)
    for fq in (10,30,60,100):
        i=np.argmin(abs(f-fq)); print('f=%3d Hz: true %.2e  rectangular %.2e (x%.1f)  Hann %.2e (x%.2f)'%(fq,St[i],Pr[i],Pr[i]/St[i],Ph[i],Ph[i]/St[i]))
    m=(f>60)&(f<120); sl=np.polyfit(np.log(f[m]),np.log(Pr[m]),1)[0]; sh=np.polyfit(np.log(f[m]),np.log(Ph[m]),1)[0]; print('slope of leakage floor 60-120 Hz: rectangular %.2f, Hann %.2f'%(sl,sh))
    fig,ax=plt.subplots(1,1,figsize=(5.4,3.4)); ax.loglog(f[1:],St[1:],'k-',label='true spectrum'); ax.loglog(f[1:],Pr[1:],'r--',label='rectangular window'); ax.loglog(f[1:],Ph[1:],'b-.',label='Hann window')
    ax.set_xlabel(r'frequency $f$ (Hz)'); ax.set_ylabel(r'PSD $S(f)$ (units$^2$/Hz)'); ax.set_ylim(1e-16,10); ax.legend(fontsize=8,loc='lower left'); fig.tight_layout(); fs.save(fig,'ch32_more5_leak',params=dict(n=n,M=M,fs=fs_))
def fig_welch():
    rng=np.random.default_rng(4); fs_=1000.; phi=0.99; N=2**16; nrep=300; Ls=[256,1024,4096]
    S=lambda f: 2/fs_*1/abs(1-phi*np.exp(-2j*np.pi*f/fs_))**2   # one-sided PSD of x_n=phi x_{n-1}+e, var e =1
    res={L:[] for L in Ls}
    for r in range(nrep):
        e=rng.standard_normal(N+5000); x=signal.lfilter([1],[1,-phi],e)[5000:]
        for L in Ls:
            f,P=signal.welch(x,fs_,window='hann',nperseg=L,noverlap=L//2); res[L].append(P)
    out={}
    for L in Ls:
        P=np.array(res[L]); f=np.fft.rfftfreq(L,1/fs_); K=2*N//L-1; nu_th=2*K/(1+2*(1/6.)**2); m=P.mean(0); sd=P.std(0); ratio=m/S(f)
        sel=(f>100)&(f<300); rs=np.mean(sd[sel]/m[sel]); nu_emp=2/rs**2; i2=np.argmin(abs(f-2.)); i0=np.argmin(abs(f-(1-phi)*fs_/(2*np.pi)))
        lo=nu_th*P/stats.chi2.ppf(0.975,nu_th); hi=nu_th*P/stats.chi2.ppf(0.025,nu_th); cov=np.mean((S(f)>=lo)&(S(f)<=hi),axis=0)
        print('L=%4d: K=%3d segments, dof nu=%.0f (theory 1.89K), rel. std measured %.3f (predicted sqrt(2/nu)=%.3f), nu_emp=%.0f; bias mean/true at f=%.1f Hz: %.3f ; at f=0 bin %.3f; coverage of 95%% CI over f in 100-300 Hz: %.3f; df=%.2f Hz'%(L,K,nu_th,rs,np.sqrt(2/nu_th),nu_emp,f[i2],ratio[i2],ratio[1],cov[sel].mean(),fs_/L))
        j=np.argmax(ratio[1:])+1; print('   max of mean/true = %.3f at f=%.1f Hz; ratio at first nonzero bin %.3f (f=%.2f Hz)'%(ratio[j],f[j],ratio[1],f[1])); out[L]=(f,P,m,ratio,rs,nu_th)
    fig,ax=plt.subplots(1,2,figsize=(9.2,3.4)); f,P,m,ratio,rs,nu=out[256]
    f4,P4,m4,r4,_,nu4=out[4096]; ff=np.logspace(-0.5,np.log10(500),400)
    ax[0].loglog(ff,S(ff),'k-',label='true'); ax[0].loglog(f[1:],P[0][1:],'r--',lw=0.9,label='$L=256$, one record'); ax[0].loglog(f4[1:],P4[0][1:],'b-.',lw=0.9,label='$L=4096$, one record')
    lo=nu4*P4[0]/stats.chi2.ppf(0.975,nu4); hi=nu4*P4[0]/stats.chi2.ppf(0.025,nu4); ax[0].fill_between(f4[1:],lo[1:],hi[1:],color='b',alpha=0.15,lw=0)
    ax[0].set_xlabel(r'frequency $f$ (Hz)'); ax[0].set_ylabel(r'PSD (units$^2$/Hz)'); ax[0].legend(fontsize=8,loc='lower left'); ax[0].text(.85,.9,'(a)',transform=ax[0].transAxes)
    for L,c,l in zip(Ls,'krb',['-','--','-.']):
        f,P,m,ratio,rs,nu=out[L]; ax[1].semilogx(f[1:],ratio[1:],color=c,ls=l,label='$L=%d$'%L)
    ax[1].axhline(1,color='grey',ls=':'); ax[1].set_xlabel(r'frequency $f$ (Hz)'); ax[1].set_ylabel('mean estimate $/$ true PSD'); ax[1].set_xlim(0.5,500); ax[1].set_ylim(0.5,1.9); ax[1].legend(fontsize=8,loc='lower right'); ax[1].text(.05,.1,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch32_more5_welch',params=dict(N=N,phi=phi,nrep=nrep,Ls=Ls))
def fig_phase():
    rng=np.random.default_rng(7); fs_=1000.; f0=10.37; A=1.; B=0.3; sig=0.3; Ti=0.02; phi=np.exp(-1/(fs_*Ti)); nb=32
    def run(nc,jit=0.):
        n=int(nc*fs_/f0); t=np.arange(n)/fs_; e=rng.standard_normal(n)*sig*np.sqrt(1-phi**2); xt=signal.lfilter([1],[1,-phi],e)
        ph=2*np.pi*f0*t; phj=ph+jit*rng.standard_normal(n) if jit>0 else ph   # phase reference with jitter (assigned phase differs from true one)
        u=2.0+A*np.cos(ph+0.5)+B*np.cos(2*ph+1.0)+xt; idx=(np.mod(phj,2*np.pi)/(2*np.pi)*nb).astype(int); pa=np.array([u[idx==b].mean() for b in range(nb)])
        return pa,u,xt
    pc=(np.arange(nb)+0.5)/nb*2*np.pi; truth=2.0+A*np.cos(pc+0.5)+B*np.cos(2*pc+1.0)
    # truth for bin averages (bin average of cos over width) -> compute accurately
    sub=np.linspace(0,1,201)[:-1]+1/400.; tb=np.array([np.mean(2.0+A*np.cos((b+sub)/nb*2*np.pi+0.5)+B*np.cos(2*(b+sub)/nb*2*np.pi+1.0)) for b in range(nb)])
    errs={}
    for nc in (25,100,400,1600):
        e=[]
        for _ in range(40): pa,u,xt=run(nc); e.append(np.sqrt(np.mean((pa-tb)**2)))
        errs[nc]=np.mean(e); print('Ncyc=%4d: rms error of phase average %.4f ; sigma_t/sqrt(Ncyc)=%.4f'%(nc,errs[nc],sig/np.sqrt(nc)))
    pa,u,xt=run(100); print('Total variance of u: %.3f ; coherent part %.3f ; turbulent %.3f ; ratio apparent/true rms turbulence %.2f'%(u.var(),(A**2+B**2)/2,xt.var(),np.sqrt(u.var()/xt.var())))
    # phase-locked residual variance
    idx=(np.mod(2*np.pi*f0*np.arange(len(u))/fs_,2*np.pi)/(2*np.pi)*nb).astype(int); res=u-pa[idx]; print('variance of u minus phase average: %.4f (sigma_t^2=%.4f)'%(res.var(),sig**2))
    for sj in (0.,0.3,0.6):
        pa2,_,_=run(400,sj); F=np.fft.rfft(pa2)/nb*2; print('jitter %.1f rad: fundamental amplitude %.3f (true %.2f, predicted attenuation exp(-s^2/2)=%.3f), 2nd harmonic %.3f (true %.2f, exp(-2 s^2)=%.3f)'%(sj,abs(F[1]),A,np.exp(-sj**2/2),abs(F[2]),B,np.exp(-2*sj**2)))
    fig,ax=plt.subplots(1,2,figsize=(9.2,3.4)); pa,u,xt=run(25); sd=sig/np.sqrt(25)
    ax[0].plot(pc/(2*np.pi),tb,'k-',label='true waveform'); ax[0].errorbar(pc/(2*np.pi),pa,2*sd,fmt='ro',ms=3,capsize=1.5,label=r'phase average, 25 cycles ($\pm2\sigma_t/\sqrt{N_c}$)'); ax[0].set_xlabel(r'phase $\phi/2\pi$'); ax[0].set_ylabel(r'$\langle u\rangle(\phi)$ (m/s)'); ax[0].legend(fontsize=7.5,loc='upper right'); ax[0].set_ylim(0.2,4.3); ax[0].text(.05,.1,'(a)',transform=ax[0].transAxes)
    ncs=np.array(list(errs)); ax[1].loglog(ncs,[errs[k] for k in ncs],'ko',label='simulation'); ax[1].loglog(ncs,sig/np.sqrt(ncs),'r--',label=r'$\sigma_t/\sqrt{N_c}$'); ax[1].set_xlabel(r'number of cycles $N_c$'); ax[1].set_ylabel('rms error of phase average (m/s)'); ax[1].legend(fontsize=8); ax[1].text(.05,.1,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch32_more5_phase',params=dict(f0=f0,A=A,B=B,sigma_t=sig,T_I=Ti,bins=nb))
def omp(Phi,y,K):
    r=y.copy(); S=[]
    for _ in range(K):
        j=int(np.argmax(abs(Phi.T@r))); S.append(j); c,*_=np.linalg.lstsq(Phi[:,S],y,rcond=None); r=y-Phi[:,S]@c
    z=np.zeros(Phi.shape[1]); z[S]=c; return z
def fig_cs():
    rng=np.random.default_rng(3); n=256; Psi=sfft.idct(np.eye(n),norm='ortho',axis=0)  # columns = DCT basis vectors, x=Psi z
    Ks=[3,6,12,24]; ms=np.arange(4,141,4); trials=100; pr={}
    t0=time.time()
    for K in Ks:
        pr[K]=[]
        for m in ms:
            ok=0
            for _ in range(trials):
                z=np.zeros(n); z[rng.choice(n,K,replace=False)]=rng.standard_normal(K); rows=rng.choice(n,m,replace=False); Phi=Psi[rows]; zh=omp(Phi,Psi[rows]@z,K); ok+=np.linalg.norm(zh-z)<1e-6*np.linalg.norm(z)
            pr[K].append(ok/trials)
        pr[K]=np.array(pr[K]); m90=ms[np.argmax(pr[K]>=0.9)]; print('K=%2d: m for 90%% success = %3d ; K ln(n/K)=%.1f ; ratio %.2f ; m at 50%% = %d'%(K,m90,K*np.log(n/K),m90/(K*np.log(n/K)),ms[np.argmax(pr[K]>=0.5)]))
    print('time %.1f s'%(time.time()-t0))
    fig,ax=plt.subplots(1,2,figsize=(9.2,3.4))
    for K,c,l in zip(Ks,'krbc',['-','--','-.',':']): ax[0].plot(ms,pr[K],color=c,ls=l,label='$K=%d$'%K)
    ax[0].set_xlabel(r'number of point samples $m$'); ax[0].set_ylabel('probability of exact recovery'); ax[0].legend(fontsize=8,loc='lower right'); ax[0].text(.05,.9,'(a)',transform=ax[0].transAxes)
    x=[K*np.log(n/K) for K in Ks]; y=[ms[np.argmax(pr[K]>=0.9)] for K in Ks]; ax[1].plot(x,y,'ko'); p=np.polyfit(x,y,1); xx=np.linspace(0,max(x)*1.05,10); ax[1].plot(xx,np.polyval(p,xx),'r--',label='linear fit')
    ax[1].set_xlabel(r'$K\ln(n/K)$'); ax[1].set_ylabel(r'$m$ for $90\%$ success'); ax[1].legend(fontsize=8,loc='upper left'); ax[1].text(.8,.1,'(b)',transform=ax[1].transAxes); print('fit m90 = %.2f*KlnnK + %.1f'%tuple(p))
    fig.tight_layout(); fs.save(fig,'ch32_more5_cs',params=dict(n=n,Ks=Ks,trials=trials))
if __name__=='__main__':
    for a in sys.argv[1:]: {'leak':fig_leak,'welch':fig_welch,'phase':fig_phase,'cs':fig_cs}[a]()
