"""Round-6 figures for ch32: PIV vorticity noise vs truncation, spectral vs finite-difference convergence, overfitting a data-driven fit, POD optimality (Eckart-Young), DNS cost table."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, sys
from scipy.optimize import brentq
def fig_piv():
    G=2*np.pi; a=1.0; rg=np.random.default_rng(0)
    def vel(x,y): r2=x**2+y**2+1e-300; f=(1-np.exp(-r2/a**2))/r2*G/(2*np.pi); return -y*f,x*f
    def om_exact(x,y): r2=x**2+y**2; return G/(np.pi*a**2)*np.exp(-r2/a**2)
    umax=0.638*G/(2*np.pi*a)*1.0; # peak azimuthal speed ~0.638*Gamma/(2 pi a) (computed below)
    r=np.linspace(1e-3,4,4000); fr=(1-np.exp(-r**2/a**2))/r*G/(2*np.pi); umax=fr.max(); print('Lamb-Oseen Gamma=2pi, a=1: peak speed %.4f at r=%.3f a ; peak vorticity %.4f'%(umax,r[np.argmax(fr)],G/(np.pi*a**2)))
    sig=0.02*umax; print('noise: sigma_u = 2%% of peak speed = %.5f'%sig)
    Ds=np.array([0.05,0.08,0.12,0.2,0.3,0.45,0.7]); out={'cd':[], 'loop':[]}; nreal=300
    for D in Ds:
        n=int(round(3*a/D)); xs=np.arange(-n,n+1)*D; X,Y=np.meshgrid(xs,xs,indexing='ij'); u0,v0=vel(X,Y); w0=om_exact(X,Y)
        for name in ('cd','loop'):
            err=[]; 
            for _ in range(nreal):
                u=u0+sig*rg.standard_normal(u0.shape); v=v0+sig*rg.standard_normal(v0.shape)
                if name=='cd': w=(v[2:,1:-1]-v[:-2,1:-1])/(2*D)-(u[1:-1,2:]-u[1:-1,:-2])/(2*D)
                else:  # circulation around the 8-point loop of half-size D, divided by area (2D)^2
                    c=lambda a_,b_: 0
                    # loop counter-clockwise starting bottom-left: bottom edge (u), right edge (v), top edge (u reversed), left edge (v reversed), trapezoid rule with midpoints
                    ub=(u[:-2,:-2]+4*u[1:-1,:-2]+u[2:,:-2])/6*2*D; vr=(v[2:,:-2]+4*v[2:,1:-1]+v[2:,2:])/6*2*D; ut=(u[:-2,2:]+4*u[1:-1,2:]+u[2:,2:])/6*2*D; vl=(v[:-2,:-2]+4*v[:-2,1:-1]+v[:-2,2:])/6*2*D
                    w=(ub+vr-ut-vl)/(2*D)**2
                err.append(w-w0[1:-1,1:-1])
            err=np.array(err); bias=err.mean(0); noise=err.std(0)
            core=np.sqrt(X[1:-1,1:-1]**2+Y[1:-1,1:-1]**2)<=1.0*a
            out[name].append((np.sqrt(np.mean(bias[core]**2)),np.mean(noise[core]),bias[len(xs)//2-1,len(xs)//2-1]))
    print('D/a   central: bias_rms noise_rms total | loop: bias_rms noise_rms total   (core r<=a; units of peak vorticity %.3f)'%(G/(np.pi*a**2)))
    for i,D in enumerate(Ds):
        c=out['cd'][i]; l=out['loop'][i]; print('%.2f  %.4f %.4f %.4f | %.4f %.4f %.4f ; theory noise sigma_u/D = %.4f ; centre bias central %.4f loop %.4f'%(D/a,c[0],c[1],np.hypot(c[0],c[1]),l[0],l[1],np.hypot(l[0],l[1]),sig/D,c[2],l[2]))
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); w0max=G/(np.pi*a**2)
    for name,col,ls_,lab in (('cd','k','-','central difference'),('loop','r','--','circulation loop')):
        o=np.array(out[name]); ax[0].loglog(Ds/a,o[:,0]/w0max,color=col,ls=ls_,marker='o',ms=3,label=lab+' (bias)'); ax[0].loglog(Ds/a,o[:,1]/w0max,color='b' if name=='cd' else 'c',ls='-.' if name=='cd' else ':',marker='s',ms=3,label=lab+' (noise)'); ax[1].loglog(Ds/a,np.hypot(o[:,0],o[:,1])/w0max,color=col,ls=ls_,marker='o',ms=3,label=lab)
    ax[0].set_xlabel(r'grid spacing $\Delta/a$'); ax[0].set_ylabel(r'rms error / peak vorticity'); ax[0].legend(fontsize=7,loc='lower left'); ax[1].set_xlabel(r'grid spacing $\Delta/a$'); ax[1].set_ylabel(r'total rms error / peak vorticity'); ax[1].legend(fontsize=8,loc='upper left')
    ax[0].text(.9,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.85,.1,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch32_more6_piv',params=dict(sigma_u='2% of peak speed',nreal=nreal))
def fig_spec():
    Ns=np.array([8,12,16,24,32,48,64,96,128,192,256,384,512]); fs_={'smooth: exp(sin x)':(lambda x:np.exp(np.sin(x)),lambda x:np.cos(x)*np.exp(np.sin(x))),'thin layer: tanh(10 sin x)':(lambda x:np.tanh(10*np.sin(x)),lambda x:10*np.cos(x)/np.cosh(10*np.sin(x))**2),'finite smoothness: |sin x|^3':(lambda x:abs(np.sin(x))**3,lambda x:3*np.sin(x)*abs(np.sin(x))*np.cos(x))}
    res={}
    def fd(f,h,order):
        c={2:[(1,1/2)],4:[(1,2/3),(2,-1/12)],6:[(1,3/4),(2,-3/20),(3,1/60)]}[order]; return sum(w*(np.roll(f,-k)-np.roll(f,k)) for k,w in c)/h
    for nm,(f,df) in fs_.items():
        for meth in ('Fourier','FD2','FD4','FD6'):
            e=[]
            for N in Ns:
                x=2*np.pi*np.arange(N)/N; h=2*np.pi/N; fx=f(x)
                if meth=='Fourier': k=np.fft.fftfreq(N,1./N); k[N//2]=0; d=np.real(np.fft.ifft(1j*k*np.fft.fft(fx)))
                else: d=fd(fx,h,int(meth[2]))
                e.append(np.max(abs(d-df(x)))/np.max(abs(df(x))))
            res[(nm,meth)]=np.array(e)
    print('smallest N (of %s) giving relative max error < 1e-6 / 1e-3:'%list(Ns))
    for nm in fs_:
        row=[]
        for meth in ('Fourier','FD2','FD4','FD6'):
            e=res[(nm,meth)]; i6=np.argmax(e<1e-6) if (e<1e-6).any() else None; i3=np.argmax(e<1e-3) if (e<1e-3).any() else None; row.append('%s: %s / %s'%(meth,Ns[i6] if i6 is not None else '>512',Ns[i3] if i3 is not None else '>512'))
        print('  %-30s'%nm+' ; '.join(row))
    fig,ax=plt.subplots(1,3,figsize=(11.5,3.3)); sty={'Fourier':('k','-'),'FD2':('r','--'),'FD4':('b','-.'),'FD6':('c',':')}
    for a,nm,t in zip(ax,fs_,('(a)','(b)','(c)')):
        for meth,(c,l) in sty.items(): a.loglog(Ns,np.maximum(res[(nm,meth)],1e-16),color=c,ls=l,marker='o',ms=2.5,label=meth)
        a.set_xlabel(r'number of grid points $N$'); a.set_ylabel('relative max error of $f^\\prime$'); a.text(.05,.1,t,transform=a.transAxes); a.set_ylim(1e-16,3)
    ax[0].legend(fontsize=8,loc='upper right'); fig.tight_layout(); fs.save(fig,'ch32_more6_spec',params=dict(Ns=list(Ns)))
def fig_overfit():
    from scipy.optimize import brentq
    kap=0.41; B=5.0
    def U(yp):
        f=lambda u: u+np.exp(-kap*B)*(np.exp(kap*u)-1-kap*u-(kap*u)**2/2-(kap*u)**3/6)-yp
        return brentq(f,0,70)
    rg=np.random.default_rng(3); n=16; yt=np.geomspace(1,1000,n); xt=np.log10(yt); sig=0.3; ut=np.array([U(y) for y in yt])+sig*rg.standard_normal(n)
    xs=np.linspace(0,3,300); us=np.array([U(10**x) for x in xs])
    degs=np.arange(1,14); tr=[];te=[];cv=[]
    for d in degs:
        c=np.polynomial.polynomial.polyfit(xt,ut,d); tr.append(np.sqrt(np.mean((np.polynomial.polynomial.polyval(xt,c)-ut)**2))); te.append(np.sqrt(np.mean((np.polynomial.polynomial.polyval(xs,c)-us)**2)))
        folds=np.arange(n)%4; e=[]
        for k in range(4):
            m=folds!=k; c2=np.polynomial.polynomial.polyfit(xt[m],ut[m],d); e.append(np.mean((np.polynomial.polynomial.polyval(xt[~m],c2)-ut[~m])**2))
        cv.append(np.sqrt(np.mean(e)))
    print('degree: train rms | 4-fold CV rms | true (test) rms vs noise-free curve  (noise sigma=%.2f, n=%d)'%(sig,n))
    for d,a,b,c in zip(degs,tr,cv,te): print('%2d  %.3f  %.3f  %.3f'%(d,a,b,c))
    print('best by CV: degree %d ; best by train error: degree %d ; best true: degree %d'%(degs[np.argmin(cv)],degs[np.argmin(tr)],degs[np.argmin(te)]))
    cb=np.polynomial.polynomial.polyfit(xt,ut,degs[np.argmin(cv)]); c14=np.polynomial.polynomial.polyfit(xt,ut,12)
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); ax[0].semilogy(degs,tr,'k-o',ms=3,label='training error'); ax[0].semilogy(degs,cv,'r--s',ms=3,label='4-fold cross-validation'); ax[0].semilogy(degs,te,'b-.^',ms=3,label='true error (noise-free curve)'); ax[0].set_xlabel('polynomial degree'); ax[0].set_ylabel(r'rms error in $U^+$'); ax[0].legend(fontsize=8,loc='upper center')
    ax[1].plot(xs,us,'k-',label='true profile'); ax[1].plot(xt,ut,'ko',ms=3,mfc='none',label='noisy data'); ax[1].plot(xs,np.polynomial.polynomial.polyval(xs,cb),'r--',label='degree %d (CV choice)'%degs[np.argmin(cv)]); ax[1].plot(xs,np.polynomial.polynomial.polyval(xs,c14),'b-.',label='degree 12'); ax[1].set_ylim(-5,30); ax[1].set_xlabel(r'$\log_{10}y^+$'); ax[1].set_ylabel(r'$U^+$'); ax[1].legend(fontsize=8,loc='upper left')
    ax[0].text(.05,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.85,.1,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch32_more6_overfit',params=dict(n=n,sigma=sig))
def fig_pod():
    rg=np.random.default_rng(1); n=200; m=60; x=np.linspace(0,1,n)
    # localised (non-periodic) structure: two Gaussian-envelope modes with random coefficients, plus noise
    phi1=np.exp(-((x-0.3)/0.08)**2); phi2=np.exp(-((x-0.65)/0.12)**2)*np.cos(12*x); a1=rg.standard_normal(m); a2=0.5*rg.standard_normal(m)
    X=np.outer(phi1,a1)+np.outer(phi2,a2); sig=0.02; Xn=X+sig*rg.standard_normal(X.shape)
    Uu,S,Vt=np.linalg.svd(Xn,full_matrices=False); tot=np.sum(S**2)
    F=np.array([np.cos(np.pi*k*x) for k in range(n)]).T; Fq,_=np.linalg.qr(F)   # orthonormal cosine basis
    print('rank r: POD rel err (computed)  sum of discarded sigma^2/total (Eckart-Young)   cosine-basis rel err')
    ep=[];ec=[];rs=np.arange(1,13)
    for r in rs:
        Xr=Uu[:,:r]@np.diag(S[:r])@Vt[:r]; e1=np.sum((Xn-Xr)**2)/tot; e2=np.sum(S[r:]**2)/tot; P=Fq[:,:r]@(Fq[:,:r].T@Xn); e3=np.sum((Xn-P)**2)/tot; ep.append(e1); ec.append(e3)
        print('%2d   %.6f   %.6f   %.6f'%(r,e1,e2,e3))
    noise_floor=sig**2*n*m/tot; print('noise floor of relative error (sigma^2 n m / total) = %.2e ; energy fractions of first modes: %s'%(noise_floor,np.round(S[:4]**2/tot,4)))
    r99=np.argmax(np.cumsum(S**2)/tot>0.99)+1; Fr=np.array([np.sum((Xn-Fq[:,:r]@(Fq[:,:r].T@Xn))**2)/tot for r in range(1,80)]); print('modes for 99%% energy: POD %d ; cosine basis %d'%(r99,np.argmax(Fr<0.01)+1))
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); ax[0].semilogy(rs,ep,'k-o',ms=3,label='POD'); ax[0].semilogy(rs,ec,'r--s',ms=3,label='cosine basis'); ax[0].axhline(noise_floor,color='grey',ls=':'); ax[0].set_xlabel('number of modes $r$'); ax[0].set_ylabel('relative squared error'); ax[0].legend(fontsize=8,loc='upper right')
    for k,(c,l) in enumerate((('k','-'),('r','--'),('b','-.'))): ax[1].plot(x,Uu[:,k]*np.sign(Uu[np.argmax(abs(Uu[:,k])),k]),color=c,ls=l,label='POD mode %d'%(k+1))
    ax[1].set_xlabel(r'position $x$'); ax[1].set_ylabel('mode amplitude'); ax[1].legend(fontsize=8,loc='upper right'); ax[0].text(.6,.5,'(a)',transform=ax[0].transAxes); ax[1].text(.05,.1,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch32_more6_pod',params=dict(n=n,m=m,sigma=sig))
def table_cost():
    print('Re_L   N_DNS=Re^(9/4)  steps~Re^(3/4)*(L/(u dt)) ... cost ~ Re^3; assume 1e3 flop per point-step, dt = 0.5 dx/u, 1 Pflop/s sustained')
    for Re in (1e3,1e4,1e5,1e6,1e8):
        N3=Re**2.25; Nx=N3**(1/3); steps=Nx*(L_over_eta:=1)*4  # crude: dt=0.5*dx/u' -> steps = 2*N_x * (T/ (L/u')) with T=10 eddy turnovers
        steps=10*2*Nx; flops=1e3*N3*steps; print('Re=%.0e: points %.2e, steps %.2e, flops %.2e, time at 1 Pflop/s: %.2e s = %.2e days'%(Re,N3,steps,flops,flops/1e15,flops/1e15/86400))
if __name__=='__main__':
    for a in sys.argv[1:]: {'piv':fig_piv,'spec':fig_spec,'overfit':fig_overfit,'pod':fig_pod,'cost':table_cost}[a]()
