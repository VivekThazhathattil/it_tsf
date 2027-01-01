"""Round-5 figures for ch29: (a) spectral exponent vs S2 slope, (b) helicity, (c) decaying 2D turbulence, (d) pseudo- vs true dissipation."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, sys, time
rng=np.random.default_rng(5)
def fig_slope():
    N=2**14; k=np.arange(1,N//2+1); dx=2*np.pi/N; alphas=[1.5,5/3,2.,3.,4.]; cols='k r b c m'.split(); ls=['-','--','-.',':',(0,(5,1,1,1,1,1))]
    r=np.logspace(-3.3,0.6,60)
    def S2(al,r): w=k**(-al); w=w/w.sum()*1.0; return np.array([2*np.sum(w*(1-np.cos(k*x))) for x in r])
    fig,ax=plt.subplots(1,3,figsize=(11.6,3.3))
    for al,c,l in zip(alphas,cols,ls):
        w=k**(-al)/np.sum(k**(-al)); ax[0].loglog(k,w,color=c,ls=l,label=r'$\alpha=%.2f$'%al)
        s=S2(al,r); ax[1].loglog(r,s,color=c,ls=l); sl=np.gradient(np.log(s),np.log(r)); ax[2].semilogx(r,sl,color=c,ls=l)
        i=np.argmin(abs(r-0.01)); print('alpha %.3f local slope of S2 at r=0.01: %.3f  prediction min(alpha-1,2)=%.3f'%(al,sl[i],min(al-1,2)))
    # realisations check for alpha=5/3 and 3
    for al,c in ((5/3,'r'),(3.,'c')):
        amp=k**(-al/2); amp/=np.sqrt(np.sum(amp**2)); acc=np.zeros(len(r)); nr=200; rr=np.unique(np.round(r/dx).astype(int)); rr=rr[(rr>=1)&(rr<N//2)]; acc=np.zeros(len(rr))
        for _ in range(nr):
            uh=np.zeros(N//2+1,complex); uh[1:]=amp*(rng.standard_normal(N//2)+1j*rng.standard_normal(N//2))/np.sqrt(2)*N/np.sqrt(2)
            u=np.fft.irfft(uh,N); acc+=np.array([np.mean((np.roll(u,-q)-u)**2) for q in rr])
        acc/=nr; sth=S2(al,rr*dx); print('alpha %.3f: realisation S2 / formula at r index (mid) = %.3f, ratio range %.3f-%.3f'%(al,acc[len(rr)//2]/sth[len(rr)//2],(acc/sth).min(),(acc/sth).max()))
        ax[1].loglog(rr*dx,acc,'o',color=c,ms=2.5,mfc='none')
    ax[0].set_xlabel(r'wavenumber $k$'); ax[0].set_ylabel(r'normalised spectrum $E_1(k)/\sigma^2\Delta k$'); ax[0].legend(fontsize=7,loc='lower left')
    ax[1].set_xlabel(r'separation $r$'); ax[1].set_ylabel(r'$S_2(r)/\sigma^2$'); ax[2].set_xlabel(r'separation $r$'); ax[2].set_ylabel(r'local slope $\mathrm{d}\ln S_2/\mathrm{d}\ln r$'); ax[2].set_ylim(-0.1,2.3)
    for a,t,x in zip(ax,('(a)','(b)','(c)'),(.88,.05,.05)): a.text(x,.9,t,transform=a.transAxes)
    fig.tight_layout(); fs.save(fig,'ch29_more5_slope',params=dict(N=N,alphas=alphas,realisations=200))
# ---------- helicity
def grid(n):
    kk=np.fft.fftfreq(n,1./n); return np.meshgrid(kk,kk,kk,indexing='ij')
def helical_field(n,p,rng,kcut=8):
    kx,ky,kz=grid(n); K=np.sqrt(kx**2+ky**2+kz**2); Ks=np.where(K==0,1,K); kv=np.array([kx,ky,kz])/Ks
    a=np.where(abs(kv[2])<0.9,1,0); t=np.array([0*kx,0*kx,0*kx+1.]) ; t2=np.array([1.+0*kx,0*kx,0*kx]); tt=np.where(abs(kv[2])<0.9,t,t2)
    e1=np.cross(kv,tt,axis=0); e1/=np.linalg.norm(e1,axis=0)+1e-30; e2=np.cross(kv,e1,axis=0)
    hp=(e1+1j*e2)/np.sqrt(2); hm=(e1-1j*e2)/np.sqrt(2)
    sp=np.where((K>0)&(K<=kcut),K**(-1.0),0.); cz=lambda: rng.standard_normal(K.shape)+1j*rng.standard_normal(K.shape)
    uh=np.sqrt(p)*sp*cz()*hp+np.sqrt(1-p)*sp*cz()*hm
    # symmetrise u(-k)=conj u(k) (keeps the helicity sign of each mode)
    flip=lambda f: np.roll(np.flip(f,axis=(1,2,3)),1,axis=(1,2,3))
    uh=0.5*(uh+np.conj(flip(uh))); return uh,kx,ky,kz,K
def helicity_stats(uh,kx,ky,kz):
    n=uh.shape[1]; cur=lambda f: np.array([1j*(ky*f[2]-kz*f[1]),1j*(kz*f[0]-kx*f[2]),1j*(kx*f[1]-ky*f[0])])
    wh=cur(uh); u=np.real(np.fft.ifftn(uh,axes=(1,2,3)))*1; w=np.real(np.fft.ifftn(wh,axes=(1,2,3)))
    E=0.5*np.mean(np.sum(u*u,0)); H=np.mean(np.sum(u*w,0)); Kabs=np.sqrt(kx**2+ky**2+kz**2); ew=0.5*np.sum(abs(uh)**2,0)/n**6*2
    bound=np.sum(Kabs*np.sum(abs(uh)**2,0))/n**6   # sum_k |k||u_k|^2 = max possible |H|
    return E,H,bound
class NS3:
    def __init__(s,n,nu): s.n=n; s.nu=nu; s.kx,s.ky,s.kz=grid(n); s.K2=s.kx**2+s.ky**2+s.kz**2; s.K2s=np.where(s.K2==0,1,s.K2); s.mask=(np.sqrt(s.K2)<n/3).astype(float)
    def rhs(s,uh):
        kx,ky,kz=s.kx,s.ky,s.kz; wh=np.array([1j*(ky*uh[2]-kz*uh[1]),1j*(kz*uh[0]-kx*uh[2]),1j*(kx*uh[1]-ky*uh[0])])
        u=np.real(np.fft.ifftn(uh,axes=(1,2,3))); w=np.real(np.fft.ifftn(wh,axes=(1,2,3))); c=np.cross(u,w,axis=0); ch=np.fft.fftn(c,axes=(1,2,3))*s.mask
        pr=(kx*ch[0]+ky*ch[1]+kz*ch[2])/s.K2s; ch=ch-np.array([kx,ky,kz])*pr; return ch-s.nu*s.K2*uh
    def step(s,uh,dt):
        k1=s.rhs(uh); k2=s.rhs(uh+0.5*dt*k1); k3=s.rhs(uh+0.5*dt*k2); k4=s.rhs(uh+dt*k3); return uh+dt/6*(k1+2*k2+2*k3+k4)
def fig_helicity():
    n=32; ps=[0,0.25,0.5,0.75,1.0]; rho=[]; rhosd=[]
    for p in ps:
        v=[]
        for _ in range(8):
            uh,kx,ky,kz,K=helical_field(n,p,rng); E,H,b=helicity_stats(uh,kx,ky,kz); v.append(H/b)
        rho.append(np.mean(v)); rhosd.append(np.std(v)); print('p=%.2f  H/sum|k||u_k|^2 = %.3f +- %.3f  (2p-1=%.2f)'%(p,rho[-1],rhosd[-1],2*p-1))
    # ABC flow
    x=2*np.pi*np.arange(n)/n; X,Y,Z=np.meshgrid(x,x,x,indexing='ij'); A=B=C=1.
    u=np.array([A*np.sin(Z)+C*np.cos(Y),B*np.sin(X)+A*np.cos(Z),C*np.sin(Y)+B*np.cos(X)]); uh=np.fft.fftn(u,axes=(1,2,3)); kx,ky,kz=grid(n)
    E,H,b=helicity_stats(uh,kx,ky,kz); print('ABC: E=%.4f (3/2), H=%.4f (3), H/(2E)=%.4f, bound sum|k||u_k|^2=%.4f'%(E,H,H/(2*E),b))
    # conservation in truncated Euler
    uh0,kx,ky,kz,K=helical_field(n,0.9,rng); ns=NS3(n,0.0); uh0=uh0*ns.mask; pr=(kx*uh0[0]+ky*uh0[1]+kz*uh0[2])/ns.K2s; uh0=uh0-np.array([kx,ky,kz])*pr
    E0,H0,_=helicity_stats(uh0,kx,ky,kz); sc=1./np.sqrt(2*E0); uh0=uh0*sc; E0,H0,_=helicity_stats(uh0,kx,ky,kz)
    def run(nu,T=3.0,dt=0.01):
        ns=NS3(n,nu); u=uh0.copy(); out=[]
        for i in range(int(T/dt)+1):
            if i%10==0:
                E,H,_=helicity_stats(u,kx,ky,kz); wh=np.array([1j*(ky*u[2]-kz*u[1]),1j*(kz*u[0]-kx*u[2]),1j*(kx*u[1]-ky*u[0])]); Z=0.5*np.sum(abs(wh)**2)/n**6; out.append((i*dt,E,H,Z))
            u=ns.step(u,dt)
        return np.array(out)
    t0=time.time(); inv=run(0.0); vis=run(0.01); print('3D runs %.1f s'%(time.time()-t0))
    print('Euler (nu=0): E/E0 range %.6f-%.6f, H/H0 range %.6f-%.6f, enstrophy Z/Z0 final %.3f'%(inv[:,1].min()/inv[0,1],inv[:,1].max()/inv[0,1],inv[:,2].min()/inv[0,2],inv[:,2].max()/inv[0,2],inv[-1,3]/inv[0,3]))
    print('nu=0.01: E/E0 final %.3f, H/H0 final %.3f, H/(2E*kbar)... H/(sum) initial %.3f'%(vis[-1,1]/vis[0,1],vis[-1,2]/vis[0,2],H0/(2*E0)))
    fig,ax=plt.subplots(1,2,figsize=(9.0,3.3))
    ax[0].errorbar(ps,rho,rhosd,fmt='ko',ms=4,capsize=2,label='random fields'); pp=np.linspace(0,1,10); ax[0].plot(pp,2*pp-1,'r--',label='$2p-1$'); ax[0].plot([1],[H/b],'bs',mfc='none',label='ABC flow')
    ax[0].set_xlabel(r'fraction $p$ of energy in positive-helicity modes'); ax[0].set_ylabel(r'$H/\sum_{\mathbf{k}}|\mathbf{k}||\hat{\mathbf{u}}_{\mathbf{k}}|^2$'); ax[0].legend(fontsize=8,loc='upper left')
    ax[1].plot(inv[:,0],inv[:,1]/inv[0,1],'k-',label=r'$E/E_0$, $\nu=0$'); ax[1].plot(inv[:,0],inv[:,2]/inv[0,2],'r--',label=r'$H/H_0$, $\nu=0$'); ax[1].plot(vis[:,0],vis[:,1]/vis[0,1],'b-.',label=r'$E/E_0$, $\nu=0.01$'); ax[1].plot(vis[:,0],vis[:,2]/vis[0,2],'c:',label=r'$H/H_0$, $\nu=0.01$')
    ax[1].set_xlabel(r'time $t$'); ax[1].set_ylabel(r'$E/E_0,\ H/H_0$'); ax[1].legend(fontsize=8,loc='lower left'); ax[1].set_ylim(0.1,1.05)
    ax[0].text(.88,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.88,.9,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch29_more5_helicity',params=dict(n=n,kcut=8,seeds=8))
# ---------- 2D decaying turbulence
def fig_2d():
    n=256; nu=2e-4; k=np.fft.fftfreq(n,1./n); kx,ky=np.meshgrid(k,k,indexing='ij'); K2=kx**2+ky**2; K2s=np.where(K2==0,1,K2); mask=(np.sqrt(K2)<n/3)
    rg=np.random.default_rng(11); Kab=np.sqrt(K2); k0=6.; amp=np.where(Kab>0,Kab/(1+(Kab/k0)**4)**1.0,0)   # |psi_k|^2 ~ shape; vorticity amplitude ~ K*...
    wh=amp*np.exp(2j*np.pi*rg.random((n,n)))*mask; w=np.real(np.fft.ifft2(wh)); wh=np.fft.fft2(w)
    def energy(wh): uh=wh/K2s; return 0.5*np.sum(abs(wh)**2/K2s)/n**4
    wh*=np.sqrt(0.5/energy(wh)); 
    def rhs(wh):
        ph=-wh/K2s; ph[0,0]=0; u=np.real(np.fft.ifft2(1j*ky*ph)); v=np.real(np.fft.ifft2(-1j*kx*ph)); wx=np.real(np.fft.ifft2(1j*kx*wh)); wy=np.real(np.fft.ifft2(1j*ky*wh))
        return -np.fft.fft2(u*wx+v*wy)*mask-nu*K2*wh
    dt=0.004; T=20.; nst=int(T/dt); rec=[]; snaps={}; t0=time.time(); wh0=wh.copy()
    from scipy import ndimage
    def diag(wh,t):
        E=energy(wh); Z=0.5*np.sum(abs(wh)**2)/n**4; P=0.5*np.sum(K2*abs(wh)**2)/n**4; kE=np.sum(np.sqrt(K2)*abs(wh)**2/K2s)/np.sum(abs(wh)**2/K2s)
        w=np.real(np.fft.ifft2(wh)); kur=np.mean(w**4)/np.mean(w**2)**2
        # vortex count: connected regions with |omega|>2 sigma_omega0 (fixed absolute threshold)
        lab,nv=ndimage.label(abs(w)>thr); sizes=ndimage.sum(np.ones_like(w),lab,range(1,nv+1)); nv=int(np.sum(sizes>=12))
        return [t,E,Z,P,kE,kur,nv]
    thr=2*np.sqrt(np.mean(np.real(np.fft.ifft2(wh0))**2))
    for i in range(nst+1):
        if i%25==0: rec.append(diag(wh,i*dt))
        if i in (0,nst//4,nst): snaps[i]=np.real(np.fft.ifft2(wh))
        k1=rhs(wh); k2=rhs(wh+0.5*dt*k1); k3=rhs(wh+0.5*dt*k2); k4=rhs(wh+dt*k3); wh=wh+dt/6*(k1+2*k2+2*k3+k4)
    rec=np.array(rec); print('2D run %.1f s'%(time.time()-t0)); 
    t,E,Z,P,kE,kur,nv=rec.T
    print('t=0: E=%.4f Z=%.3f <k>_E=%.2f kurt=%.2f vortices=%d ; t=%.0f: E/E0=%.3f Z/Z0=%.3f <k>_E=%.2f kurt=%.2f vortices=%d'%(E[0],Z[0],kE[0],kur[0],nv[0],t[-1],E[-1]/E[0],Z[-1]/Z[0],kE[-1],kur[-1],nv[-1]))
    dEdt=np.gradient(E,t); dZdt=np.gradient(Z,t); print('check dE/dt=-2 nu Z: max rel dev (t>1) %.4f ; dZ/dt=-2 nu P: %.4f'%(np.max(abs(dEdt+2*nu*Z)[t>1]/abs(2*nu*Z)[t>1]),np.max(abs(dZdt+2*nu*P)[t>1]/abs(2*nu*P)[t>1])))
    for tt in (0,5,10,20): i=np.argmin(abs(t-tt)); print('  t=%4.1f  E/E0=%.3f  Z/Z0=%.3f  <k>_E=%.2f  kurtosis=%.2f  vortices=%d'%(t[i],E[i]/E[0],Z[i]/Z[0],kE[i],kur[i],nv[i]))
    fig=plt.figure(figsize=(9.6,5.6)); g=fig.add_gridspec(2,6)
    a0=fig.add_subplot(g[0,0:2]); a1=fig.add_subplot(g[0,2:4]); a2=fig.add_subplot(g[0,4:6]); b0=fig.add_subplot(g[1,0:3]); b1=fig.add_subplot(g[1,3:6])
    ims=[snaps[0],snaps[nst//4],snaps[nst]]; ts=[0,T/4,T]
    for a,im,tt,l in zip((a0,a1,a2),ims,ts,'(a)(b)(c)'.replace(')',') ').split()): a.imshow(im.T,origin='lower',extent=[0,2*np.pi,0,2*np.pi],cmap='RdBu_r',vmin=-ims[0].std()*4,vmax=ims[0].std()*4); a.set_xlabel(r'$x$'); a.set_ylabel(r'$y$'); a.text(.04,.9,l+r' $t=%g$'%tt,transform=a.transAxes,bbox=dict(fc='w',ec='none',pad=1.5))
    b0.plot(t,E/E[0],'k-',label=r'$E/E_0$'); b0.plot(t,Z/Z[0],'r--',label=r'$Z/Z_0$'); b0.plot(t,kE/kE[0],'b-.',label=r'$\langle k\rangle_E/\langle k\rangle_{E,0}$'); b0.plot(t,nv/nv[0],'c:',label=r'vortex count $/$ initial'); b0.set_xlabel(r'time $t$'); b0.set_ylabel('normalised value'); b0.legend(fontsize=8,loc='lower left'); b0.set_ylim(0,1.15); b0.text(.9,.9,'(d)',transform=b0.transAxes)
    kk=np.arange(1,n//3); 
    for key,c,l,lab in ((0,'k','-','$t=0$'),(nst,'r','--','$t=%g$'%T)):
        wk=np.fft.fft2(snaps[key]); Ek=np.zeros(len(kk)); Kr=np.sqrt(K2)
        for j,q in enumerate(kk): m=(Kr>=q-0.5)&(Kr<q+0.5); Ek[j]=np.sum(abs(wk[m])**2/K2s[m])/n**4/2
        b1.loglog(kk,Ek,color=c,ls=l,label=lab)
    b1.loglog(kk[8:60],6e-4*kk[8:60]**-3.,color='b',ls=':',label=r'$k^{-3}$'); b1.set_xlabel(r'wavenumber $k$'); b1.set_ylabel(r'$E(k)$'); b1.legend(fontsize=8,loc='lower left'); b1.text(.9,.9,'(e)',transform=b1.transAxes); b1.set_ylim(1e-14,1)
    fig.tight_layout(); fs.save(fig,'ch29_more5_2d',params=dict(n=n,nu=nu,dt=dt,T=T,k0=k0))
# ---------- pseudo vs true dissipation
def fig_eps():
    n=64; nu=1.0; kx,ky,kz=grid(n); K=np.sqrt(kx**2+ky**2+kz**2); Ks=np.where(K==0,1,K); rg=np.random.default_rng(3)
    # isotropic solenoidal Gaussian field: u_hat = P(k) g, spectrum E(k)~k^-5/3 exp(-(k/12)^2)
    amp=np.where(K>0,np.sqrt(K**(-5/3-2)*np.exp(-(K/12.)**2)),0); g=np.array([rg.standard_normal(K.shape)+1j*rg.standard_normal(K.shape) for _ in range(3)])*amp
    kv=np.array([kx,ky,kz])/Ks; g=g-kv*np.sum(kv*g,0); uh=0.5*(g+np.conj(np.roll(np.flip(g,axis=(1,2,3)),1,axis=(1,2,3))))
    D=lambda f,a: np.real(np.fft.ifftn(1j*(kx,ky,kz)[a]*f,axes=(0,1,2)))
    grad=np.array([[D(uh[i],j) for j in range(3)] for i in range(3)])   # grad[i][j]=du_i/dx_j
    S=0.5*(grad+grad.transpose(1,0,2,3,4)); eps_true=2*nu*np.mean(np.sum(S*S,axis=(0,1))); eps_ps=nu*np.mean(np.sum(grad*grad,axis=(0,1))); eps_iso=15*nu*np.mean(grad[0][0]**2)
    print('periodic box: eps_true=%.6e  eps_pseudo=%.6e  rel diff=%.2e ; 15 nu <u_x^2>/eps=%.3f ; max |div u|/rms grad=%.2e'%(eps_true,eps_ps,(eps_ps-eps_true)/eps_true,eps_iso/eps_true,abs(sum(grad[i][i] for i in range(3))).max()/np.sqrt(np.mean(grad**2))))
    # sub-box averages
    res={}
    for m in (8,16,32):
        r1=[];r2=[];r3=[]
        for _ in range(300):
            o=rg.integers(0,n-m,3); sl=(slice(o[0],o[0]+m),slice(o[1],o[1]+m),slice(o[2],o[2]+m))
            et=2*nu*np.mean(np.sum(S[(slice(None),slice(None))+sl]**2,axis=(0,1))); ep=nu*np.mean(np.sum(grad[(slice(None),slice(None))+sl]**2,axis=(0,1))); ei=15*nu*np.mean(grad[0][0][sl]**2)
            r1.append(ep/et); r2.append(ei/et); r3.append(ei/ep)
        res[m]=(np.array(r1),np.array(r2),np.array(r3)); print('sub-box %2d^3 (%d%% of the box side): pseudo/true mean %.3f sd %.3f ; 15nu<u_x^2>/true mean %.3f sd %.3f ; 15nu<u_x^2>/pseudo mean %.3f sd %.3f'%(m,100*m//n,res[m][0].mean(),res[m][0].std(),res[m][1].mean(),res[m][1].std(),res[m][2].mean(),res[m][2].std()))
    fig,ax=plt.subplots(1,2,figsize=(9.0,3.3)); ms=[8,16,32]
    ax[0].errorbar(ms,[res[m][0].mean() for m in ms],[res[m][0].std() for m in ms],fmt='ko-',ms=4,capsize=2,label=r'pseudo $/$ true'); ax[0].errorbar(np.array(ms)*1.04,[res[m][1].mean() for m in ms],[res[m][1].std() for m in ms],fmt='r^--',ms=4,capsize=2,label=r'$15\nu\langle u_x^2\rangle/$true')
    ax[0].axhline(1,color='grey',ls=':'); ax[0].set_xlabel(r'sub-box side $m$ (grid points)'); ax[0].set_ylabel('ratio of box averages'); ax[0].legend(fontsize=8,loc='upper right'); ax[0].set_xscale('log',base=2); ax[0].set_xticks(ms); ax[0].set_xticklabels(ms); ax[0].set_ylim(0.2,1.9)
    ax[1].hist(res[16][0],bins=30,color='k',histtype='step',label=r'pseudo $/$ true'); ax[1].hist(res[16][1],bins=30,color='r',histtype='step',ls='--',label=r'$15\nu\langle u_x^2\rangle/$true'); ax[1].set_xlabel('ratio, sub-boxes of side $16$'); ax[1].set_ylabel('count (300 boxes)'); ax[1].legend(fontsize=8,loc='upper right')
    ax[0].text(.05,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.05,.9,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch29_more5_eps',params=dict(n=n,nu=nu,boxes=300))
if __name__=='__main__':
    for a in sys.argv[1:]: {'slope':fig_slope,'hel':fig_helicity,'2d':fig_2d,'eps':fig_eps}[a]()
