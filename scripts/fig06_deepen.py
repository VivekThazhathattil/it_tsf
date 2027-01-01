from figstyle import *
from scipy.stats import norm, chi2, ncx2
from scipy.special import gammaln
rng=np.random.default_rng(6)
# 1 radial tug of war + concentration probability
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9));r=np.linspace(0,8,801);n=10
g=np.exp(-r**2/2);v=r**(n-1)/(np.sqrt(n-1))**(n-1);lg=(n-1)*np.log(r[1:]+0)-r[1:]**2/2;p=np.exp(lg-lg.max());p=np.r_[0,p]
ax[0].plot(r,g,'b--',label=r'density factor $e^{-r^2/2}$');ax[0].plot(r,v/v.max(),'g-.',label=r'area factor $r^{n-1}$')
ax[0].plot(r,p,'r-',label='product = pdf of $r$');ax[0].axvline(3,color='k',ls=':',lw=0.8)
ax[0].set_ylim(0,1.75);ax[0].set_xlabel(r'$r=\|z\|/\sigma$');ax[0].set_ylabel('weight (each curve scaled to max 1)',fontsize=9);ax[0].legend(loc='upper right',fontsize=7.5);ax[0].text(0.2,0.4,r'peak $\sqrt{n-1}=3$',fontsize=8)
N=np.unique(np.logspace(0,4,60).astype(int));lo,hi=0.9,1.1
pr=chi2.cdf(N*hi**2,N)-chi2.cdf(N*lo**2,N)
ax[1].semilogx(N,pr,'r-');ax[1].set_xlabel('dimension $n$');ax[1].set_ylabel(r'$\Pr(0.9<\|Z\|/\sqrt{n\sigma^2}<1.1)$');ax[1].set_ylim(0,1.02)
for k in [1,10,100,1000]: print('conc',k,chi2.cdf(k*hi**2,k)-chi2.cdf(k*lo**2,k))
fig.subplots_adjust(wspace=0.35);save(fig,'ch06_radial_tug',params=dict(n=10))
# 2 pythagoras
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9));P=3.;s2=1.
for n,c,l in [(10,'k','-'),(100,'r','--'),(1000,'b','-.')]:
    x=np.zeros(n);x[0]=np.sqrt(n*P);Z=rng.standard_normal((20000,n))*np.sqrt(s2);Y=x+Z
    ax[0].hist((Y**2).sum(1)/n,bins=80,density=True,histtype='step',color=c,ls=l,label=f'$n={n}$')
    cs=(Z@x)/(np.linalg.norm(x)*np.linalg.norm(Z,axis=1));ax[1].hist(cs,bins=80,density=True,histtype='step',color=c,ls=l,label=f'$n={n}$')
    print('pyth',n,(Y**2).sum(1).mean()/n,((Y**2).sum(1)/n).std(),cs.std(),1/np.sqrt(n),np.degrees(np.arccos(1/np.sqrt(n))))
ax[0].axvline(P+s2,color='k',ls=':',lw=0.8);ax[0].set_xlim(0,10);ax[0].set_xlabel(r'$\|Y^n\|^2/n$');ax[0].set_ylabel('density');ax[0].legend(fontsize=8)
ax[1].set_xlim(-1,1);ax[1].set_ylim(0,14);ax[1].set_xlabel(r'$\cos\theta$ between $Z^n$ and $x^n$');ax[1].set_ylabel('density');ax[1].legend(fontsize=8)
fig.subplots_adjust(wspace=0.3);save(fig,'ch06_pythag',params=dict(P=P,sigma2=s2,seed=6))
# 3 voronoi
fig,ax=plt.subplots(1,2,figsize=(6.8,3.3));th=np.arange(8)*np.pi/4;cw=np.c_[np.cos(th),np.sin(th)]*1.0
gx=np.linspace(-2,2,400);G=np.dstack(np.meshgrid(gx,gx));cell=np.argmin(((G[:,:,None,:]-cw[None,None])**2).sum(-1),-1)
for a,sg in zip(ax,[0.2,0.45]):
    a.contour(gx,gx,cell,levels=np.arange(0.5,7.5),colors='0.6',linewidths=0.6)
    w=rng.integers(0,8,3000);y=cw[w]+sg*rng.standard_normal((3000,2));d=np.argmin(((y[:,None]-cw[None])**2).sum(-1),1);err=(d!=w).mean()
    a.plot(y[d==w,0],y[d==w,1],'.',color='k',ms=1.5,alpha=0.5);a.plot(y[d!=w,0],y[d!=w,1],'.',color='r',ms=3)
    a.plot(cw[:,0],cw[:,1],'bo',ms=5);a.add_patch(plt.Circle((0,0),1,fill=False,ls=':',color='b',lw=0.8))
    a.set_xlim(-2,2);a.set_ylim(-2,2);a.set_aspect('equal');a.set_xlabel('$x_1$');a.set_ylabel('$x_2$');a.text(-1.9,1.7,rf'$\sigma={sg}$, error $={100*err:.1f}\%$',fontsize=9);print('vor',sg,err)
fig.subplots_adjust(wspace=0.3);save(fig,'ch06_voronoi',params=dict(seed=6))
# 4 units
fig,ax=plt.subplots(1,2,figsize=(6.8,2.7));u=np.linspace(-2,2,500)
ax[0].plot(u,norm.pdf(u,scale=0.5),'r-');ax[0].set_xlabel("$u'$ [m/s]");ax[0].set_ylabel('$f$ [s/m]');ax[0].text(0.35,0.55,'peak 0.80 s/m\n$h=1.05$ bits',transform=ax[0].transAxes,fontsize=9)
ax[1].plot(100*u,norm.pdf(100*u,scale=50),'b-');ax[1].set_xlabel("$u'$ [cm/s]");ax[1].set_ylabel('$f$ [s/cm]');ax[1].text(0.35,0.55,'peak 0.0080 s/cm\n$h=7.69$ bits',transform=ax[1].transAxes,fontsize=9)
fig.subplots_adjust(wspace=0.35);save(fig,'ch06_units',params=dict(sigma_ms=0.5))
print('units',0.5*np.log2(2*np.pi*np.e*0.25),0.5*np.log2(2*np.pi*np.e*0.25)+np.log2(100))
# 5 cantor + scaling
fig,ax=plt.subplots(figsize=(4.4,3.0));ax=[ax,None]
def cantor(x,d=12):
    F=np.zeros_like(x);lo=np.zeros_like(x);w=1.0;acc=np.zeros_like(x);t=x.copy();val=np.zeros_like(x);sc=0.5;alive=np.ones_like(x,bool)
    for _ in range(d):
        th=t*3;dig=np.floor(th);m=alive&(dig==1);val[m]+=sc;alive&=(dig!=1);val[alive&(dig==2)]+=sc;t=np.where(alive,th-dig,t);sc/=2
    return val
x=np.linspace(0,1-1e-9,20001);ax[0].plot(x,cantor(x),'r-');ax[0].set_xlabel('$x$');ax[0].set_ylabel('$F(x)$ (Cantor staircase)')
ax[0].plot([0,1],[0,1],'k:',lw=0.8)
save(fig,'ch06_cantor')
fig,ax=plt.subplots(figsize=(4.8,3.0));ax=[None,ax]
xx=np.linspace(-6,6,1201)
for c,col,ls in [(1,'k','-'),(2,'r','--'),(0.5,'b','-.')]:
    ax[1].plot(xx,norm.pdf(xx,scale=c),color=col,ls=ls,label=rf'$c={c}$, $h={0.5*np.log2(2*np.pi*np.e)+np.log2(c):.2f}$ bits')
ax[1].set_xlim(-6,6);ax[1].set_xlabel('$y$');ax[1].set_ylabel(r'$f_{cX}(y)$');ax[1].legend(fontsize=8)
save(fig,'ch06_scaling')
# 6 uv ellipses
fig,ax=plt.subplots(figsize=(4.8,3.4));K=np.array([[4,-0.75],[-0.75,0.64]]);L=np.linalg.cholesky(K);z=L@rng.standard_normal((2,500));t=np.linspace(0,2*np.pi,200)
ax.plot(z[0],z[1],'.',color='k',ms=2,alpha=0.5)
for Kc,c,ls,lab in [(K,'r','-',r'$\rho=-0.47$'),(np.diag(np.diag(K)),'b','--',r'$\rho=0$ (same variances)')]:
    e=np.linalg.cholesky(Kc)@np.array([np.cos(t),np.sin(t)])*2;ax.plot(e[0],e[1],color=c,ls=ls,label=lab)
ax.set_aspect('equal');ax.set_xlim(-6,6);ax.set_ylim(-3,3);ax.set_xlabel(r"$u'/u_\tau$");ax.set_ylabel(r"$v'/u_\tau$");ax.legend(loc='lower right',fontsize=8)
save(fig,'ch06_uv_ellipse',params=dict(K=K.tolist(),seed=6))
d=np.linalg.det(K);print('uv',d,1.5*np.log2(2*np.pi*np.e)+0.5*np.log2(d*1.0),np.sqrt(1-0.75**2/(4*0.64)),0.5*np.log2(1-0.75**2/(4*0.64)))
# 7 divergence vs partition
fig,ax=plt.subplots(figsize=(5.2,3.2));Dt=0.5*np.log2(np.e);ks=np.arange(1,121);out=[]
for k in ks:
    e=np.array([-np.inf,np.inf]) if k==1 else np.r_[-np.inf,[0.5] if k==2 else np.linspace(-5,6,k-1),np.inf]
    p=np.diff(norm.cdf(e,1,1));q=np.diff(norm.cdf(e,0,1));m=(p>1e-300)&(q>1e-300);out.append((p[m]*np.log2(p[m]/q[m])).sum())
ax.plot(ks,out,'r-',label='quantised $D([P]_{\\mathcal{A}}\\|[Q]_{\\mathcal{A}})$');ax.axhline(Dt,color='k',ls='--',label=rf'$D(P\|Q)={Dt:.4f}$ bits')
ax.set_xlabel('number of cells in the partition');ax.set_ylabel('bits');ax.legend(loc='lower right');ax.set_xscale('log');save(fig,'ch06_div_partition')
print('div',out[0],out[1],out[3],out[9],out[-1],Dt)
# 8 P' vs P
fig,ax=plt.subplots(1,2,figsize=(6.8,2.8));s=np.linspace(0.5,1.5,800)
for a,Pp in zip(ax,[1.0,0.9]):
    for n,c,l in [(100,'r','--'),(1000,'b','-')]:
        a.plot(s,n/Pp*chi2.pdf(n*s/Pp,n),color=c,ls=l,label=f'$n={n}$');print('pp',Pp,n,1-chi2.cdf(n/Pp,n))
    a.axvline(1,color='k',ls=':',lw=0.8);a.set_xlabel(r'$\|x^n\|^2/n$ (power constraint at 1)');a.set_ylabel('density');a.legend(fontsize=8);a.set_ylim(0,None)
ax[0].text(0.52,3.7*0+0.1,"$P'=P$",fontsize=9);ax[1].text(0.52,0.1,"$P'=0.9P$",fontsize=9)
fig.subplots_adjust(wspace=0.3);save(fig,'ch06_pprime')
# 9 bins
fig,ax=plt.subplots(1,2,figsize=(6.8,2.7));xx=np.linspace(-3.5,3.5,500)
for a,D in zip(ax,[1.0,0.25]):
    e=np.arange(-8,8+D,D)[np.abs(np.arange(-8,8+D,D))<=4+1e-9] if False else np.arange(-4,4+D/2,D);p=np.diff(norm.cdf(e));p=p[p>0]
    a.bar(e[:-1],p/D,width=D,align='edge',fc='0.8',ec='k',lw=0.5);a.plot(xx,norm.pdf(xx),'r-')
    H=-(p*np.log2(p)).sum();a.text(0.03,0.85,rf'$\Delta={D}$: $H(X_\Delta)={H:.2f}$ bits'+'\n'+rf'$h+\log_2(1/\Delta)={0.5*np.log2(2*np.pi*np.e)+np.log2(1/D):.2f}$',transform=a.transAxes,fontsize=8.5);print('bins',D,H)
    a.set_xlim(-3.5,3.5);a.set_ylim(0,0.6);a.set_xlabel('$x/\\sigma$');a.set_ylabel('bar height $p_i/\\Delta$')
fig.subplots_adjust(wspace=0.3);save(fig,'ch06_bins')
