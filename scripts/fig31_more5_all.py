"""Round-5 figures for ch31: (a) de Bruijn identity for a diffusing blob, (b) CBL growth from a sounding, (c) well-mixed condition for random-walk dispersion."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, sys, time
def fig_bruijn():
    N=4096; L=2*np.pi; x=L*np.arange(N)/N; dx=L/N; k=np.fft.fftfreq(N,dx/(2*np.pi)); D=0.05
    g=lambda m,s: sum(np.exp(-0.5*((x-m-j*L)/s)**2) for j in (-1,0,1))
    c0=0.6*g(1.5,0.15)+0.4*g(3.6,0.25); c0/=c0.sum()*dx; ch0=np.fft.fft(c0)
    def at(t):
        c=np.real(np.fft.ifft(ch0*np.exp(-D*k**2*t))); c=np.maximum(c,1e-300); cx=np.real(np.fft.ifft(1j*k*np.fft.fft(c)))
        h=-np.sum(c*np.log(c))*dx; m=c>1e-25; J=np.sum(cx[m]**2/c[m])*dx; rel=np.sum(c*np.log(c*L))*dx; return h,J,rel
    ts=np.linspace(0,60,601); H=[];Jv=[];R=[]
    for t in ts: h,J,r=at(t); H.append(h); Jv.append(J); R.append(r)
    H,Jv,R=map(np.array,(H,Jv,R)); dH=np.gradient(H,ts)
    for t in (0.5,2,5,10,20):
        i=np.argmin(abs(ts-t)); print('t=%4.1f h=%.4f dh/dt(finite diff)=%.5f D*J=%.5f  rel.entropy(bits)=%.4f'%(ts[i],H[i],dH[i],D*Jv[i],R[i]/np.log(2)))
    i=slice(5,-5); print('max rel deviation dh/dt vs D J (t in 0.5..59.5): %.2e'%np.max(abs(dH[i]-D*Jv[i])/(D*Jv[i])))
    dR=np.gradient(R,ts); print('d(rel entropy)/dt = -D*J_rel check, max rel dev (t<30):',np.max(abs(dR[5:300]+D*Jv[5:300]-0*Jv[5:300]) )); 
    sl=np.polyfit(ts[400:600],np.log(R[400:600]),1)[0]; print('late-time decay rate of relative entropy %.4f  (2D=%.4f)'%(-sl,2*D)); print('final h=%.4f ln(2pi)=%.4f ; h0=%.4f'%(H[-1],np.log(L),H[0]))
    # Gaussian check on the line: h=0.5 ln(2 pi e (s0^2+2Dt))
    s0=0.3; print('Gaussian: dh/dt=D/(s0^2+2Dt) =',D/(s0**2+2*D*1.0),'= D*J with J=1/sigma^2 =',D/(s0**2+2*D*1.0))
    fig,ax=plt.subplots(1,2,figsize=(9.2,3.4))
    ax[0].plot(ts[:200],dH[:200],'k-',label=r'$\mathrm{d}h/\mathrm{d}t$ (finite differences)'); ax[0].plot(ts[:200:6],D*Jv[:200:6],'ro',ms=3,mfc='none',label=r'$D\,J(c)$'); ax[0].set_xlabel(r'time $t$'); ax[0].set_ylabel(r'entropy rate (nats per unit time)'); ax[0].legend(fontsize=8,loc='upper right'); ax[0].text(.05,.1,'(a)',transform=ax[0].transAxes)
    ax[1].semilogy(ts,R/np.log(2),'k-',label='relative entropy to uniform'); ax[1].semilogy(ts[300:],R[300]/np.log(2)*np.exp(-2*D*(ts[300:]-ts[300])),'r--',label=r'$\propto\mathrm{e}^{-2Dt}$'); ax[1].set_xlabel(r'time $t$'); ax[1].set_ylabel('bits'); ax[1].legend(fontsize=8); ax[1].text(.05,.1,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch31_more5_bruijn',params=dict(N=N,D=D))
def fig_cbl():
    g=9.81; z0=np.array([0,200,1000,3000.]); th0=np.array([285.,288.,290.4,296.4]); th=lambda z: np.interp(z,z0,th0)
    zz=np.linspace(0,3000,30001); N2=lambda z0_,z1_: g/np.mean(th0)*(th(z1_)-th(z0_))/(z1_-z0_)
    print('N stable layer %.4f s^-1, residual layer %.4f s^-1'%(np.sqrt(N2(0,200)),np.sqrt(N2(200,1000))))
    H0=0.15; T=6*3600.; ts=np.linspace(0,T,2161)
    def encroach(t):
        # find z_i with int_0^zi (th(zi)-th(z)) dz = H0 t
        f=lambda zi: np.trapezoid(th(zi)-th(zz[zz<=zi]),zz[zz<=zi])-H0*t
        from scipy.optimize import brentq
        return brentq(f,1,2999)
    zi=[encroach(t) for t in ts[1:]]; zi=np.array([0]+zi)
    def ode(A,t_end=T,dt=5.,zi0=None):
        zi_=encroach(600.) if zi0 is None else zi0; t=600.; thm=th(zi_)-1e-3; out=[(t,zi_)]
        # start at t=600 s with encroachment solution (mixed-layer theta equal to env theta at zi)
        thm=th(zi_)
        while t<t_end:
            D=max(th(zi_)-thm,1e-3); we=A*H0/D if A>0 else None
            if A==0:
                gam=(th(zi_+1)-th(zi_))/1.; we=(H0/ zi_)/max(gam,1e-9)  # dz/dt = H0/(gam z_i) for locally uniform gradient
                thm=th(zi_)
            else:
                thm+=(1+A)*H0/zi_*dt
            zi_+=we*dt; t+=dt; 
            if abs(t%600)<dt/2: out.append((t,zi_))
        return np.array(out)
    gam3=3e-3; print('analytic uniform gradient 3 K/km: zi(t)=sqrt(2 H0 t/gam): 2h %.0f m, 6h %.0f m  with (1+2A),A=0.2: 6h %.0f m'%(np.sqrt(2*H0*7200/gam3),np.sqrt(2*H0*T/gam3),np.sqrt(2*1.4*H0*T/gam3)))
    for h in (1,2,3,4,6): i=np.argmin(abs(ts-h*3600)); print('encroachment from sounding t=%d h: z_i=%.0f m, theta_m=%.2f K'%(h,zi[i],th(zi[i])))
    # exact zero-order-jump model with entrainment ratio A, uniform gradient above 1000 m region test
    def jump(A,zi0,t0,t_end,dt=2.):
        zi_=zi0; thm=th(zi_)-0.0; t=t0; thm=th(zi_)  # start with no jump
        res=[(t,zi_)]; 
        while t<t_end:
            Dl=max(th(zi_)-thm,0.05); we=A*H0/Dl; thm+=(1+A)*H0/zi_*dt; zi_+=we*dt; t+=dt; res.append((t,zi_))
        return np.array(res)
    for A in (0.0,0.2):
        pass
    # pure uniform-gradient test of (1+2A) law
    def uni(A,gam=3e-3,z0=300.,t0=0,t_end=21600,dt=2.):
        zi_=z0; thm=0.; th_env=lambda z: gam*z; thm=th_env(zi_)+0.2; t=t0
        while t<t_end:
            Dl=th_env(zi_)-thm
            if Dl<0.02: Dl=0.02
            we=A*H0/Dl; thm+=(1+A)*H0/zi_*dt; zi_+=we*dt; t+=dt
        return zi_
    # the law: zi^2 = 2(1+2A) H0 t/gam + const; check using increments of zi^2
    for A in (0.1,0.2,0.3):
        z1=uni(A,t_end=3*3600); z2=uni(A,t_end=6*3600); sl=(z2**2-z1**2)/(3*3600.)*3e-3/(2*H0); print('A=%.1f: (z6^2-z3^2) gam/(2 H0 dt) = %.3f ; 1+2A=%.2f'%(A,sl,1+2*A))
    wstar=lambda z: (g/np.mean(th0)*H0*z)**(1/3.)
    for h in (2,4,6): i=np.argmin(abs(ts-h*3600)); print('t=%d h: w*=%.2f m/s, turnover z_i/w*=%.0f s = %.1f min'%(h,wstar(zi[i]),zi[i]/wstar(zi[i]),zi[i]/wstar(zi[i])/60))
    fig,ax=plt.subplots(1,2,figsize=(9.2,3.4)); z=np.linspace(0,3000,300)
    ax[0].plot(th(z),z,'k-',label=r'sounding $\theta(z)$'); 
    for h,c,l in ((1,'r','--'),(3,'b','-.'),(6,'c',':')):
        i=np.argmin(abs(ts-h*3600)); zi_=zi[i]; ax[0].plot(np.where(z<zi_,th(zi_),th(z)),z,color=c,ls=l,label=r'$t=%d$ h'%h)
    ax[0].set_xlabel(r'potential temperature $\theta$ (K)'); ax[0].set_ylabel(r'height $z$ (m)'); ax[0].legend(fontsize=8,loc='upper left'); ax[0].text(.8,.1,'(a)',transform=ax[0].transAxes)
    ax[1].plot(ts/3600,zi,'k-',label='encroachment from the sounding'); ax[1].plot(ts/3600,np.sqrt(2*H0*ts/gam3)+0*ts,'r--',label=r'$\sqrt{2H_0t/\gamma}$, $\gamma=3$ K/km'); ax[1].set_ylim(0,2600); ax[1].set_xlabel(r'time $t$ (h)'); ax[1].set_ylabel(r'$z_i$ (m)'); ax[1].legend(fontsize=8,loc='upper left'); ax[1].text(.85,.1,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch31_more5_cbl',params=dict(H0=H0))
def fig_walk():
    rng=np.random.default_rng(2); n=20000; K0=1.; eps=0.01
    K=lambda z: K0*(eps+4*z*(1-z)); dK=lambda z: K0*4*(1-2*z); dt=1e-4; nst=int(2.0/dt)
    res={}
    for name,corr in (('naive',0.),('corrected',1.)):
        z=rng.random(n); snaps=[]
        for i in range(nst+1):
            if i in (0,nst//10,nst//2,nst): snaps.append(z.copy())
            z=z+corr*dK(z)*dt+np.sqrt(2*K(z)*dt)*rng.standard_normal(n); z=np.where(z<0,-z,z); z=np.where(z>1,2-z,z)
        res[name]=snaps
    for name in res:
        for j,t in enumerate((0,0.2,1.0,2.0)):
            zs=res[name][j]; print('%s t=%.1f: fraction in lowest 5%% %.3f, central 50%% (0.25-0.75) %.3f, highest 5%% %.3f (uniform: 0.05, 0.5, 0.05)'%(name,t,np.mean(zs<0.05),np.mean((zs>0.25)&(zs<0.75)),np.mean(zs>0.95)))
    zg=np.linspace(0.0005,0.9995,1000); w=1/K(zg); w/=np.trapezoid(w,zg)
    fig,ax=plt.subplots(1,2,figsize=(9.2,3.4)); b=np.linspace(0,1,41)
    for nm,c,l,lab in (('naive','r','-','naive: $\\mathrm{d}z=\\sqrt{2K\\mathrm{d}t}\\,\\xi$'),('corrected','k','--','with drift $K^\\prime\\mathrm{d}t$')):
        h,_=np.histogram(res[nm][-1],bins=b,density=True); ax[0].step(0.5*(b[1:]+b[:-1]),h,where='mid',color=c,ls=l,label=lab)
    ax[0].plot(zg,w,'b:',label=r'$\propto1/K$'); ax[0].set_ylim(0,4); ax[0].set_xlabel(r'$z/h$'); ax[0].set_ylabel('particle density (normalised)'); ax[0].legend(fontsize=7.5,loc='upper center'); ax[0].text(.05,.1,'(a)',transform=ax[0].transAxes)
    ax[1].plot(zg,K(zg),'k-'); ax[1].set_xlabel(r'$z/h$'); ax[1].set_ylabel(r'$K(z)/K_0$'); ax[1].text(.05,.9,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch31_more5_walk',params=dict(n=n,dt=dt,T=2.0,eps=eps))
if __name__=='__main__':
    for a in sys.argv[1:]: {'bruijn':fig_bruijn,'cbl':fig_cbl,'walk':fig_walk}[a]()
