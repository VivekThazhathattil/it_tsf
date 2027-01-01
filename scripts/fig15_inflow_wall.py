from figstyle import *
from scipy.integrate import solve_bvp
rng=np.random.default_rng(7)
# 1 reflection coefficient of convective outflow BC for acoustic wave
r=np.linspace(0,3,400); fig,ax=plt.subplots(figsize=(5.2,3.0)); ax.plot(r,np.abs((r-1)/(r+1)),'r'); 
for M,m in [(0.1,'o'),(0.5,'s')]: ax.plot(M*0+ M/1,abs((M-1)/(M+1)),'ko',ms=4) if False else None
ax.plot([0.1,0.5,1],[abs((x-1)/(x+1)) for x in (0.1,0.5,1)],'ko'); 
for x,t in [(0.1,'$M=0.1$ (low-speed wake)'),(0.5,'$M=0.5$')]: ax.annotate(t,(x,abs((x-1)/(x+1))),xytext=(x+0.3,abs((x-1)/(x+1))-0.05),fontsize=8,arrowprops=dict(arrowstyle='-',lw=.5))
ax.set(xlabel=r'$U_c/c_s$',ylabel=r'$|R|=|U_c-c_s|/(U_c+c_s)$',xlim=(0,3),ylim=(0,1.05)); fig.tight_layout(); save(fig,'ch15_outflow_R')
# 2 tiling of precursor
N=4000; L=1.; x=np.arange(N)/N*40.  # 40 integral lengths
def sig(n,Lp):  # periodic random signal with von Karman-like spectrum on period Lp
    k=np.fft.rfftfreq(n,Lp/n)*2*np.pi; A=(1/(1+(k*1.)**2)**(5/12)); A[0]=0; ph=np.exp(2j*np.pi*rng.random(len(k))); s=np.fft.irfft(A*ph*np.sqrt(n),n); return s/s.std()
Lp=8.; n0=int(N*Lp/40.); p=sig(n0,Lp); tiled=np.tile(p,5)
real=sig(N,40.)
def acf(s,m):
    s=s-s.mean(); return np.array([np.mean(s[:len(s)-j]*s[j:]) for j in range(m)])/np.var(s)
m=int(N*20/40); lag=np.arange(m)*40./N
fig,ax=plt.subplots(1,2,figsize=(6.8,2.8)); ax[0].plot(x,tiled,'r',lw=.8); [ax[0].axvline(Lp*i,color='gray',ls=':',lw=.7) for i in range(1,5)]
ax[0].set(xlabel=r'$x/L_{int}$',ylabel=r'$u/u_{rms}$',xlim=(0,40))
ax[1].plot(lag,acf(tiled,m),'r',label='tiled precursor ($L_p=8L_{int}$)'); ax[1].plot(lag,acf(real,m),'k--',label='long independent record'); ax[1].set(xlabel=r'separation $r/L_{int}$',ylabel=r'$R_{uu}(r)$',xlim=(0,20),ylim=(-0.6,1.05)); ax[1].legend(fontsize=7,loc='upper right')
fig.tight_layout(); save(fig,'ch15_tiling',params={'Lp':Lp,'seed':7})
# 3 vortex method
M=70; xs=rng.random((M,2)); G=rng.choice([-1,1],M)*0.02; sg=0.05
gx,gy=np.meshgrid(np.linspace(0,1,120),np.linspace(0,1,120)); u=np.zeros_like(gx); v=np.zeros_like(gx)
for (xi,yi),gm in zip(xs,G):
    for sx in (-1,0,1):
        for sy in (-1,0,1):
            dx=gx-xi-sx; dy=gy-yi-sy; r2=dx**2+dy**2+1e-12; f=gm/(2*np.pi*r2)*(1-np.exp(-r2/sg**2)); u+=-dy*f; v+=dx*f
fig,ax=plt.subplots(1,2,figsize=(6.8,3.0),gridspec_kw={'width_ratios':[1,1.1]})
ax[0].streamplot(gx,gy,u,v,color='k',density=1.2,linewidth=.6,arrowsize=.6); ax[0].scatter(xs[:,0],xs[:,1],c=np.where(G>0,'r','b'),s=10,zorder=3); ax[0].set_aspect('equal'); ax[0].set(xlabel=r'$y/H$',ylabel=r'$z/H$',xlim=(0,1),ylim=(0,1))
rr=np.logspace(-2.5,0,200)*0.5; ax[1].loglog(rr/sg,1/(2*np.pi*rr)*0.02/ (0.02/(2*np.pi*sg)),'k--',label='point vortex $\\propto 1/r$'); ax[1].loglog(rr/sg,(1-np.exp(-rr**2/sg**2))/(rr/sg),'r',label='Gaussian-core vortex (regularised)')
ax[1].set(xlabel=r'$r/\sigma$',ylabel=r'$u_\theta\,2\pi\sigma/\Gamma$',xlim=(3e-2,10),ylim=(2e-2,30)); ax[1].legend(fontsize=7,loc='lower left'); fig.tight_layout(); save(fig,'ch15_vortex_method',params={'M':M,'sigma':sg,'seed':7})
# 4 transition vs Tu
Tu=np.logspace(-1,np.log10(6),200); Rth=163+np.exp(6.91-Tu); Rth2=400*Tu**-0.625
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9)); ax[0].semilogx(Tu,Rth,'r',label='Abu-Ghannam--Shaw'); ax[0].plot(Tu,Rth2,'b--',label=r'Mayle: $400\,Tu^{-5/8}$'); ax[0].set(xlabel=r'free-stream turbulence $Tu$ [\%]',ylabel=r'$Re_{\theta,tr}$',xlim=(0.1,6),ylim=(0,1200)); ax[0].legend(fontsize=7)
ax[1].loglog(Tu,(Rth/0.664)**2,'r'); ax[1].loglog(Tu,(Rth2/0.664)**2,'b--'); ax[1].set(xlabel=r'free-stream turbulence $Tu$ [\%]',ylabel=r'$Re_{x,tr}$ (Blasius $\theta$)',xlim=(0.1,6),ylim=(3e4,5e6))
fig.tight_layout(); save(fig,'ch15_transition_Tu'); print('Rex',[( t,((163+np.exp(6.91-t))/0.664)**2) for t in (0.1,1,3)])
# 5 wall law / grid placement
k_,B_=0.41,5.0; up=np.logspace(-3,np.log10(26),400); yp=up+np.exp(-k_*B_)*(np.exp(k_*up)-1-k_*up-(k_*up)**2/2-(k_*up)**3/6)
fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.semilogx(yp,up,'r',label="Spalding's law"); yy=np.logspace(-1,1,50); ax.semilogx(yy,yy,'b--',label=r'$u^+=y^+$'); yy=np.logspace(np.log10(15),4,50); ax.semilogx(yy,np.log(yy)/k_+B_,'k-.',label=r'$u^+=\kappa^{-1}\ln y^++B$')
ax.axvspan(0.5,1.5,color='c',alpha=.25); ax.axvspan(50,100,color='m',alpha=.2); ax.text(0.55,22,'wall-resolved\n first point',fontsize=7); ax.text(50,3,'wall-modelled\n first point',fontsize=7)
ax.set(xlabel=r'$y^+$',ylabel=r'$u^+$',xlim=(0.1,1e4),ylim=(0,28)); ax.legend(fontsize=7,loc='lower right'); fig.tight_layout(); save(fig,'ch15_wall_law')
# worked example: wall model
nu=1.5e-5; U1=24.; y1=1e-3
from scipy.optimize import brentq
ut=brentq(lambda u:U1/u-(np.log(y1*u/nu)/k_+B_),0.05,3); print('wall model u_tau',ut,'y1+',y1*ut/nu,'tau_w/rho',ut**2)
Rex=30*2/nu; Cf=0.0576*Rex**-0.2; ut2=30*np.sqrt(Cf/2); print('Rex',Rex,'Cf',Cf,'ut',ut2,'dnu',nu/ut2,'dy1(y+=1)',nu/ut2,'dy(60)',60*nu/ut2)
# 6 Falkner-Skan
def fs(beta,eta_max=12):
    def ode(e,y): return [y[1],y[2],-y[0]*y[2]-beta*(1-y[1]**2)]
    bc=lambda ya,yb:[ya[0],ya[1],yb[1]-1]; e=np.linspace(0,eta_max,400); y0=np.zeros((3,400)); y0[1]=np.tanh(e); y0[0]=e-1; y0[2]=0.5*np.exp(-e)
    s=solve_bvp(ode,bc,e,y0,tol=1e-8,max_nodes=20000); return s
fig,ax=plt.subplots(1,2,figsize=(6.6,3.0)); 
for b,l,c in [(1.0,'-','k'),(0.,'--','r'),(-0.1,'-.','b'),(-0.19,':','m'),(-0.1988,(0,(5,1,1,1,1,1)),'g')]:
    s=fs(b); e=np.linspace(0,8,200); ax[0].plot(s.sol(e)[1],e,color=c,ls=l,label=r'$\beta=%.4f$'%b if b==-0.1988 else r'$\beta=%.2f$'%b); print(b,'f\'\'(0)',s.sol(0)[2])
ax[0].set(xlabel=r'$u/U_e$',ylabel=r'$\eta$',xlim=(0,1.05),ylim=(0,8)); ax[0].legend(fontsize=7,loc='upper left')
bs=np.linspace(-0.1988,1,40); ax[1].plot(bs,[fs(b).sol(0)[2] for b in bs],'r'); ax[1].axhline(0,color='k',lw=.6); ax[1].set(xlabel=r'$\beta$',ylabel=r"$f''(0)\propto\tau_w$",xlim=(-0.2,1),ylim=(0,1.4))
fig.tight_layout(); save(fig,'ch15_falknerskan')
# 7 thickened flame
def flame(D,om,h,T=20.,L=260.,x_init=5.):
    x=np.arange(0,L,h); c=0.5*(1-np.tanh((x-x_init)/(8*h))); dt=min(0.2*h*h/D,0.1/om); n=int(T/dt); pos=[]
    xf=lambda c:np.interp(0.5,c[::-1],x[::-1])
    for i in range(n):
        if i==n//2: p1=xf(c)
        cc=np.pad(c,1,mode='edge'); c=c+dt*(D*(cc[2:]-2*cc[1:-1]+cc[:-2])/h**2+om*c*(1-c))
    return x,c,(xf(c)-p1)/(T/2)
fig,ax=plt.subplots(figsize=(5.2,3.0)); out={}
for nm,(D,om,h,l,col) in {'thin flame, fine grid ($h=0.05$)':(1,25,0.05,'-','k'),'thin flame, coarse grid ($h=0.5$)':(1,25,0.5,':','b'),'thickened $F=10$, coarse grid ($h=0.5$)':(10,2.5,0.5,'--','r')}.items():
    xx,cc,sp=flame(D,om,h); xf=np.interp(0.5,cc[::-1],xx[::-1]); out[nm]=sp; ax.plot(xx-xf,cc,color=col,ls=l,label=nm+', $s=%.2f$'%sp,marker='o' if h>0.1 else None,ms=2.5)
print(out,'theory',2*np.sqrt(25))
ax.set(xlabel=r'$x-x_f$',ylabel='progress variable $c$',xlim=(-8,8),ylim=(-0.02,1.05)); ax.legend(fontsize=6.5,loc='upper right'); fig.tight_layout(); save(fig,'ch15_thickened_flame',params={'t':20,'D,omega':'1,25 (thin); 10,2.5 (thickened)'})
