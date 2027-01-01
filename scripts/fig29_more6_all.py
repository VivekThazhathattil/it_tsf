"""Round-6 figures for ch29: Betchov/derivative skewness and SGS a-priori test from a small DNS, spectral flux, ESS on GOY data, closure toy, scales of real flows."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, time, sys, os
n=64; nu=0.004; dt=0.004; kk1=np.fft.fftfreq(n,1./n); kx,ky,kz=np.meshgrid(kk1,kk1,kk1,indexing='ij'); K2=kx**2+ky**2+kz**2; K=np.sqrt(K2); K2s=np.where(K2==0,1,K2)
kv=[kx,ky,kz]; mask=(np.abs(kx)<n/3)&(np.abs(ky)<n/3)&(np.abs(kz)<n/3)
def proj(a): d=(kx*a[0]+ky*a[1]+kz*a[2])/K2s; return np.array([a[0]-kx*d,a[1]-ky*d,a[2]-kz*d])
def rhs(uh):
    u=np.real(np.fft.ifftn(uh,axes=(1,2,3))); w=np.array([[np.real(np.fft.ifftn(1j*kv[j]*uh[i])) for j in range(3)] for i in range(3)]) # w[i][j]=du_i/dx_j
    adv=np.array([sum(u[j]*w[i][j] for j in range(3)) for i in range(3)]); nl=-np.fft.fftn(adv,axes=(1,2,3))*mask
    return proj(nl)-nu*K2*uh, nl
def run(T=1.5,seed=1):
    rg=np.random.default_rng(seed); amp=np.where(K>0,np.sqrt(K**-2.*np.exp(-(K/5.)**2)*(K**4/(K**4+16.**2))),0)*mask  # energy peak near k~4
    g=np.array([rg.standard_normal(K.shape)+1j*rg.standard_normal(K.shape) for _ in range(3)])*amp; g=proj(g)
    u=np.real(np.fft.ifftn(g,axes=(1,2,3))); u=np.array(u)*(1/np.sqrt(np.mean(np.sum(u**2,0))/3)); uh=np.fft.fftn(u,axes=(1,2,3))*mask; uh=proj(uh)
    out=[]; nst=int(round(T/dt)); t0=time.time()
    for i in range(nst+1):
        if i%10==0:
            gr=np.array([[np.real(np.fft.ifftn(1j*kv[j]*uh[a])) for j in range(3)] for a in range(3)])
            S=0.5*(gr+gr.transpose(1,0,2,3,4)); om=np.array([gr[2][1]-gr[1][2],gr[0][2]-gr[2][0],gr[1][0]-gr[0][1]])
            Pw=np.mean(np.einsum('i...,j...,ij...->...',om,om,S)); S3=np.mean(np.einsum('ij...,jk...,ki...->...',S,S,S)); d3=np.mean([np.mean(gr[a][a]**3) for a in range(3)]); d2=np.mean([np.mean(gr[a][a]**2) for a in range(3)])
            out.append((i*dt,Pw,S3,d3,d2))
        if i==nst: break
        a,_=rhs(uh); b,_=rhs(uh+dt*a); uh=uh+dt/2*(a+b)   # Heun
        if i%50==0: print('dns step',i,nst,'%.1fs'%(time.time()-t0),flush=True)
    return uh,np.array(out)
def fig_dns(load=False):
    if load:
        z=np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','notes','ch29_more6_dns.npz')); uh,o=z['uh'],z['o']
    else: uh,o=run()
    t=o[:,0]; Pw,S3,d3,d2=o[:,1],o[:,2],o[:,3],o[:,4]; skew=d3/d2**1.5
    print('t   skew(du/dx)   P_omega/(-4/3 S3)   P_omega/d3')
    for j in range(0,len(t),20): print('%.2f  %.3f  %.5f  %.2f'%(t[j],skew[j],Pw[j]/(-4/3*S3[j]) if abs(S3[j])>0 else np.nan,Pw[j]/d3[j] if abs(d3[j])>0 else np.nan))
    j=-1; print('final t=%.2f: skewness=%.3f ; Betchov P_omega=%.5f vs -4/3 S3=%.5f (rel diff %.1e) ; P_omega/<(du/dx)^3> = %.2f'%(t[j],skew[j],Pw[j],-4/3*S3[j],(Pw[j]+4/3*S3[j])/Pw[j],Pw[j]/d3[j]))
    if not load: np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','notes','ch29_more6_dns.npz'),uh=uh,o=o)
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); ax[0].plot(t,skew,'k-'); ax[0].axhline(0,color='grey',ls=':'); ax[0].set_xlabel('time $t$ (code units)'); ax[0].set_ylabel(r'derivative skewness $S_{\partial u}$')
    m=t>0.3; ax[1].plot(t[m],Pw[m],'k-',label=r'$\langle\omega_i\omega_jS_{ij}\rangle$'); ax[1].plot(t[m],-4/3*S3[m],'r--',label=r'$-\frac{4}{3}\langle S_{ij}S_{jk}S_{ki}\rangle$'); ax[1].set_xlabel('time $t$ (code units)'); ax[1].set_ylabel('(time units)$^{-3}$'); ax[1].legend(fontsize=8,loc='upper right')
    ax[0].text(.05,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.05,.1,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch29_more6_betchov',params=dict(n=n,nu=nu,dt=dt))
    return uh
def filt_gauss(f,D): return np.real(np.fft.ifftn(np.fft.fftn(f)*np.exp(-K2*D**2/24.)))
def fig_sgs(uh):
    u=np.real(np.fft.ifftn(uh,axes=(1,2,3))); kc=n/8.; D=np.pi/kc; res={}; 
    for name,F in (('sharp',lambda f: np.real(np.fft.ifftn(np.fft.fftn(f)*(K<=kc)))),('Gaussian',lambda f: filt_gauss(f,D))):
        ub=np.array([F(u[i]) for i in range(3)]); ubh=np.fft.fftn(ub,axes=(1,2,3))
        gr=np.array([[np.real(np.fft.ifftn(1j*kv[j]*ubh[i])) for j in range(3)] for i in range(3)]); Sb=0.5*(gr+gr.transpose(1,0,2,3,4))
        tau=np.array([[F(u[i]*u[j])-ub[i]*ub[j] for j in range(3)] for i in range(3)]); Pi=-np.sum(tau*Sb,axis=(0,1))
        Sm=np.sqrt(2*np.sum(Sb*Sb,axis=(0,1))); Ps=D**2*Sm**3  # Smagorinsky production with Cs=1 (nu_t=D^2|S|)
        cs2=np.mean(Pi)/np.mean(Ps); corr=np.corrcoef(Pi.ravel(),Ps.ravel())[0,1]; back=np.mean(Pi<0)
        # backscatter share of total forward flux
        fw=np.mean(np.where(Pi>0,Pi,0)); bk=np.mean(np.where(Pi<0,-Pi,0))
        res[name]=(Pi,Ps,cs2); print('%s filter (kc=%.1f, Delta=%.3f): <Pi>=%.4f; fraction of volume with Pi<0: %.1f%%; forward %.4f backscatter %.4f; Cs^2 fitted (mean match)=%.4f (Cs=%.3f); correlation(Pi,Pi_Smag)=%.3f; Smagorinsky has Pi<0: %.1f%%'%(name,kc,D,np.mean(Pi),100*back,fw,bk,cs2,np.sqrt(abs(cs2)),corr,100*np.mean(Ps<0)))
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); 
    for (nm,(Pi,Ps,cs2)),c,l in zip(res.items(),'kr',('-','--')):
        s=np.mean(Pi); h,b=np.histogram(Pi/s,bins=np.linspace(-6,12,120),density=True); ax[0].plot(0.5*(b[1:]+b[:-1]),h,color=c,ls=l,label=nm+' filter')
    ax[0].axvline(0,color='grey',ls=':'); ax[0].set_xlabel(r'$\Pi/\langle\Pi\rangle$'); ax[0].set_ylabel('probability density'); ax[0].set_yscale('log'); ax[0].set_ylim(1e-4,1); ax[0].legend(fontsize=8,loc='upper right')
    Pi,Ps,cs2=res['Gaussian']; sel=np.random.default_rng(0).choice(Pi.size,4000,replace=False); ax[1].plot(Ps.ravel()[sel]*cs2/np.mean(Pi),Pi.ravel()[sel]/np.mean(Pi),'k.',ms=2); ax[1].axhline(0,color='grey',ls=':'); ax[1].plot([0,12],[0,12],'r--'); ax[1].set_xlabel(r'Smagorinsky $\Pi_s/\langle\Pi\rangle$ (fitted $C_s$)'); ax[1].set_ylabel(r'true $\Pi/\langle\Pi\rangle$'); ax[1].set_xlim(0,12); ax[1].set_ylim(-8,14)
    ax[0].text(.05,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.05,.9,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch29_more6_sgs',params=dict(kc=kc,n=n))
def fig_flux(uh):
    uh2,nl=rhs(uh); T=np.real(np.sum(np.conj(uh)*proj(nl),axis=0))/n**6   # transfer per mode (energy: 0.5 d|u|^2/dt = Re(u* N))
    kb=np.arange(0,n//2+1); shell=np.rint(K).astype(int); Tk=np.array([T[shell==s].sum() for s in kb]); Pi=-np.cumsum(Tk)
    gr=np.array([[np.real(np.fft.ifftn(1j*kv[j]*uh[a])) for j in range(3)] for a in range(3)]); S=0.5*(gr+gr.transpose(1,0,2,3,4)); eps=2*nu*np.mean(np.sum(S*S,axis=(0,1)))
    Ek=np.array([0.5*np.sum(np.abs(uh[:,shell==s])**2)/n**6 for s in kb]); print('eps=%.4f; max flux %.4f at k=%d; flux/eps at k=3,5,8,12,20: %s ; sum of transfer=%.2e; energy=%.4f'%(eps,Pi.max(),kb[np.argmax(Pi)],np.round([Pi[s]/eps for s in (3,5,8,12,20)],3),Tk.sum(),Ek.sum()))
    D=2*nu*K2*np.sum(np.abs(uh)**2,axis=0)/2/n**6; Dk=np.array([D[shell==s].sum() for s in kb]); print('dissipation share below k=8: %.2f ; cumulative D(k)+Pi(k) check at k=20: %.4f vs eps %.4f (nonlinear flux out of k plus dissipation below k = - dE/dt of modes below k... )'%(np.sum(Dk[:9])/Dk.sum(),Pi[20]+np.sum(Dk[:21]),eps))
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); ax[0].loglog(kb[1:],Ek[1:],'k-'); ax[0].set_xlabel(r'wavenumber $k$'); ax[0].set_ylabel(r'$E(k)$'); ax[1].semilogx(kb[1:],Pi[1:]/eps,'k-',label=r'flux $\Pi(k)/\varepsilon$'); ax[1].semilogx(kb[1:],np.cumsum(Dk)[1:]/eps,'r--',label=r'dissipation below $k$, $/\varepsilon$'); ax[1].axhline(0,color='grey',ls=':'); ax[1].set_xlabel(r'wavenumber $k$'); ax[1].legend(fontsize=8,loc='upper left')
    ax[0].text(.05,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.9,.5,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch29_more6_flux',params=dict(n=n,nu=nu))
def fig_ess():
    d=np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','notes','ch29_goy.npz')); kn=d['kn']; ps=[1,2,3,4,5,6]; S={p:d['S%d'%p] for p in ps}
    ln=np.log(kn); direct=lambda p,i0,i1: np.polyfit(ln[i0:i1],-np.log(S[p][i0:i1]),1)[0]  # S_p ~ k^{-zeta_p}
    zd={}; ze={}; ze2={}
    for p in ps:
        zd[p]=direct(p,3,8); zd[p]=zd[p]
        ze[p]=np.polyfit(np.log(S[3][3:8]),np.log(S[p][3:8]),1)[0]; ze2[p]=np.polyfit(np.log(S[3][3:12]),np.log(S[p][3:12]),1)[0]
    print('GOY data, N=16 shells; S_p=<|u_n|^p> ~ k_n^{-zeta_p}')
    print('p  direct(n=3..7)  ESS(n=3..7)  ESS(n=3..11, into dissipation range)  [zeta_p/zeta_3 for the direct fit]')
    for p in ps: print('%d  %.3f  %.3f  %.3f   %.3f'%(p,zd[p],ze[p]*zd[3],ze2[p]*zd[3],zd[p]/zd[3]))
    # local slopes
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); cols='k r b c'.split(); ls=['-','--','-.',':']
    for p,c,l in zip((2,4,6),cols,ls):
        loc=np.gradient(np.log(S[p]),ln); ax[0].semilogx(kn[:13],-loc[:13],color=c,ls=l,label=r'$p=%d$'%p)
        ax[1].plot(np.log10(S[3][:13]),np.log10(S[p][:13]),color=c,marker='o',ms=3,ls=l,label=r'$p=%d$'%p)
        zdw=np.polyfit(ln[3:12],-np.log(S[p][3:12]),1)[0]; print('p=%d: direct fit over n=3..11 gives %.3f (zeta_p/zeta_3 = %.3f) vs inertial n=3..7 %.3f ; ESS(n=3..11)=%.3f'%(p,zdw,zdw/np.polyfit(ln[3:12],-np.log(S[3][3:12]),1)[0],zd[p]/zd[3],ze2[p]))
    ax[0].set_xlabel(r'wavenumber $k_n$'); ax[0].set_ylabel(r'local slope $-\mathrm{d}\ln S_p/\mathrm{d}\ln k$'); ax[1].set_xlabel(r'$\log_{10}S_3$'); ax[1].set_ylabel(r'$\log_{10}S_p$'); ax[0].legend(fontsize=8,loc='upper left'); ax[1].legend(fontsize=8,loc='upper left')
    ax[0].text(.45,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.85,.05,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch29_more6_ess',source_data=['notes/ch29_goy.npz'],params=dict(N=16,lam=2,nu=2e-5))
    for p in (2,4,6):
        loc=np.gradient(np.log(S[p]),ln); locE=np.gradient(np.log(S[p]),np.log(S[3])); print('p=%d  local k-slope at n=4,7,10,12: %s ; ESS slope: %s'%(p,np.round(-loc[[4,7,10,12]],2),np.round(locE[[4,7,10,12]],2)))
def fig_closure():
    from scipy.integrate import solve_ivp
    u0=np.linspace(0.1,1.9,20001); t=np.linspace(0,6,121)
    ex=np.array([np.mean(u0/(1+u0*tt)) for tt in t]); ex2=np.array([np.mean((u0/(1+u0*tt))**2) for tt in t])
    m1=solve_ivp(lambda s,y:[-y[0]**2],[0,6],[1.0],t_eval=t,rtol=1e-10).y[0]
    def g(s,y):
        m,v=y   # <u^2>=m^2+v ; <u^3>=m^3+3 m v (Gaussian closure)
        return [-(m*m+v),-2*(m**3+3*m*v)+2*m*(m*m+v)]   # d<u^2>/dt=-2<u^3>, var'=d<u^2>/dt-2 m m'
    m2=solve_ivp(g,[0,6],[1.0,np.var(u0)],t_eval=t,rtol=1e-10).y[0]
    print('toy closure: u_t=-u^2, u0~U(0.1,1.9): at t=1,3,6 exact <u>=%s ; mean-field %s ; Gaussian-variance %s'%tuple(np.round([ex[[20,60,120]],m1[[20,60,120]],m2[[20,60,120]]],4)))
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); ax[0].plot(t,ex,'k-',label='exact ensemble mean'); ax[0].plot(t,m1,'r--',label=r'closure 1: $\langle u^2\rangle=\langle u\rangle^2$'); ax[0].plot(t,m2,'b-.',label='closure 2: variance kept')
    ax[0].set_xlabel(r'time $t$'); ax[0].set_ylabel(r'mean $\langle u\rangle$'); ax[0].legend(fontsize=8,loc='upper right')
    ax[1].semilogy(t[1:],abs(m1-ex)[1:]/ex[1:],'r--',label='closure 1'); ax[1].semilogy(t[1:],abs(m2-ex)[1:]/ex[1:],'b-.',label='closure 2'); ax[1].set_xlabel(r'time $t$'); ax[1].set_ylabel(r'relative error of $\langle u\rangle$'); ax[1].legend(fontsize=8,loc='lower right')
    print('rel error closure1 at t=1,3,6: %s ; closure 2: %s'%(np.round(abs(m1-ex)[[20,60,120]]/ex[[20,60,120]],5),np.round(abs(m2-ex)[[20,60,120]]/ex[[20,60,120]],6)))
    ax[0].text(.05,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.6,.5,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch29_more6_closure',params=dict(u0='U(0.1,1.9)'))
def table_real():
    nu_a=1.5e-5; nu_w=1.0e-6
    rows=[('wind tunnel grid turbulence',0.15,0.05,nu_a),('atmospheric boundary layer (100 m)',0.5,100.,nu_a),('stirred water tank',0.02,0.05,nu_w),('ocean mixed layer',0.01,10.,nu_w)]
    print('system  u\'(m/s)  L(m)  nu  eps=u^3/L  eta  tau_eta  Re_L  Re_lambda(=sqrt(15 Re_L))  (L/eta)^3')
    for nm,u,L,nu in rows:
        eps=u**3/L; eta=(nu**3/eps)**.25; tau=(nu/eps)**.5; ReL=u*L/nu; Rl=np.sqrt(15*ReL); print('%-36s %.3f %.3g %.1e  %.2e  %.2e m  %.2e s  %.2e  %.0f  %.1e'%(nm,u,L,nu,eps,eta,tau,ReL,Rl,(L/eta)**3))
if __name__=='__main__':
    for a in sys.argv[1:]:
        if a in('dns','dnsload'): uh=fig_dns(a=='dnsload'); fig_sgs(uh); fig_flux(uh)
        else: {'ess':fig_ess,'closure':fig_closure,'table':table_real}[a]()
