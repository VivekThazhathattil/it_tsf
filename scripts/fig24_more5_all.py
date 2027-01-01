import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.integrate import quad
g=9.81
# ---- Q1 rotating bucket
R,h0=0.10,0.05
Oc=2/R*np.sqrt(g*h0); print('Q1 Omega_c',Oc,'rpm',Oc*60/2/np.pi)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2)); r=np.linspace(-R,R,401)
for rpm,c,ls in [(0,'k','-'),(60,'r','--'),(100,'b','-.'),(Oc*60/2/np.pi,'c',':')]:
    Om=rpm*2*np.pi/60; zs=h0-Om**2*R**2/(4*g)+Om**2*r**2/(2*g)
    ax[0].plot(r*100,zs*100,c=c,ls=ls,label='%.0f rpm'%rpm); print('rpm %.1f Om %.3f centre %.4f rim %.4f dh %.4f'%(rpm,Om,zs[200],zs[0],zs[0]-zs[200]))
ax[0].axhline(0,c='0.5',lw=0.8); ax[0].set_xlabel('$r$ (cm)'); ax[0].set_ylabel('free-surface height $z_s$ (cm)'); ax[0].legend(loc='upper center')
Om=np.linspace(0.1,25,200); ax[1].plot(Om*60/2/np.pi,Om**2*R**2/(2*g)*100,'k-',label='rim minus centre')
ax[1].plot(Om*60/2/np.pi,np.full_like(Om,2*h0*100),'r--',label='$2h_0$: dry bottom'); ax[1].set_ylim(0,25)
ax[1].set_xlabel('rotation rate (rpm)'); ax[1].set_ylabel(r'$z_s(R)-z_s(0)=\Omega^2R^2/2g$ (cm)'); ax[1].legend(loc='upper left')
fig.tight_layout(); fs.save(fig,'ch24_more5_bucket',params=dict(R=R,h0=h0))
print('mirror f for Om=0.785',g/(2*0.785**2),' Om for f=10 m',np.sqrt(g/20))
# ---- Q2 KL decay
nu=1e-6; sp0,sq0,m=1e-3,2e-3,3e-3
def D(t):
    sp2=sp0**2+2*nu*t; sq2=sq0**2+2*nu*t
    return 0.5*np.log(sq2/sp2)+(sp2+m**2)/(2*sq2)-0.5
def dD(t):
    sp2=sp0**2+2*nu*t; sq2=sq0**2+2*nu*t; a=1/sq2-1/sp2; b=-m/sq2; return -nu*(a**2*sp2+b**2)
t=np.linspace(0,20,2001); Dn=D(t)/np.log(2)
print('Q2 D0 bits',D(0)/np.log(2),'check dD',(D(1.001)-D(0.999))/0.002,dD(1.0))
for tt in [0,1,2,5,10,20,50]: print(' t',tt,'D bits',D(tt)/np.log(2))
tt=np.linspace(0,200,200001); Dd=D(tt)/np.log(2); print(' t at D<0.1 bit',tt[np.argmax(Dd<0.1)],' <0.01', tt[np.argmax(Dd<0.01)], 'D(5)/D0',D(5)/D(0))
# numerical KL via grid check
y=np.linspace(-0.03,0.03,200001)
def KLnum(tv):
    sp2=sp0**2+2*nu*tv; sq2=sq0**2+2*nu*tv
    p=np.exp(-y**2/(2*sp2))/np.sqrt(2*np.pi*sp2); q=np.exp(-(y-m)**2/(2*sq2))/np.sqrt(2*np.pi*sq2)
    return np.trapezoid(p*np.log(p/q),y)
print(' KL num vs closed',KLnum(3.0),D(3.0))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2)); yy=y*1e3
for tv,c,ls in [(0,'k','-'),(5,'r','--'),(20,'b','-.')]:
    sp2=sp0**2+2*nu*tv; sq2=sq0**2+2*nu*tv
    p=np.exp(-y**2/(2*sp2))/np.sqrt(2*np.pi*sp2); q=np.exp(-(y-m)**2/(2*sq2))/np.sqrt(2*np.pi*sq2)
    ax[0].plot(yy,p*1e-3,c=c,ls=ls,label='$p$, $t=%d$ s'%tv); ax[0].plot(yy,q*1e-3,c=c,ls=ls,lw=0.8,alpha=0.6)
ax[0].set_xlim(-8,10); ax[0].set_xlabel('$y$ (mm)'); ax[0].set_ylabel('density per mm (1/mm)'); ax[0].legend()
ax[1].plot(t,Dn,'k-'); ax[1].set_xlabel('$t$ (s)'); ax[1].set_ylabel('$D(p_t\\|q_t)$ (bits)')
fig.tight_layout(); fs.save(fig,'ch24_more5_kl',params=dict(nu=nu,sp0=sp0,sq0=sq0,m=m))
# ---- Q3 annulus
mu=1e-3; G=100.; R1,R2=2e-3,5e-3
L=np.log(R2/R1)
u=lambda r: G/(4*mu)*((R2**2-r**2)-(R2**2-R1**2)*np.log(R2/r)/L)
rm=np.sqrt((R2**2-R1**2)/(2*np.log(R2/R1)))
Q=np.pi*G/(8*mu)*(R2**4-R1**4-(R2**2-R1**2)**2/L)
Qn=quad(lambda r:2*np.pi*r*u(r),R1,R2)[0]
print('Q3 rm',rm,'umax',u(rm),'Q',Q,Qn,'Ub',Q/(np.pi*(R2**2-R1**2)),'pipe R2 Q',np.pi*G*R2**4/(8*mu))
du=lambda r,e=1e-9:(u(r+e)-u(r-e))/(2*e)
tau1=-mu*(u(R1+1e-9)-u(R1))/1e-9*(-1); 
tau1=mu*(u(R1+1e-7)-u(R1))/1e-7; tau2=-mu*(u(R2)-u(R2-1e-7))/1e-7
print(' tau1',tau1,'tau2',tau2,'F1',tau1*2*np.pi*R1,'F2',-tau2*2*np.pi*R2,'GA',G*np.pi*(R2**2-R1**2),'frac inner',(rm**2-R1**2)/(R2**2-R1**2), 'F1/GA',tau1*2*np.pi*R1/(G*np.pi*(R2**2-R1**2)))
print(' r_m/R2 for kappa',[(k,np.sqrt((1-k**2)/(2*np.log(1/k)))) for k in [0.01,0.1,0.4,0.9,0.99]])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2)); r=np.linspace(R1,R2,300)
ax[0].plot(r*1e3,u(r)*1e3,'k-'); ax[0].axvline(rm*1e3,c='r',ls='--'); ax[0].set_xlabel('$r$ (mm)'); ax[0].set_ylabel('$u$ (mm/s)')
ax[0].text(rm*1e3+0.05,5,'$r_m=%.2f$ mm'%(rm*1e3),color='r')
for kap,c,ls in [(0.01,'k','-'),(0.2,'r','--'),(0.5,'b','-.'),(0.9,'c',':')]:
    r1=kap; ur=lambda r:((1-r**2)-(1-kap**2)*np.log(1/r)/np.log(1/kap))/ (1) ; rr=np.linspace(kap,1,200)
    uu=((1-rr**2)-(1-kap**2)*np.log(1/rr)/np.log(1/kap)); ax[1].plot((rr-kap)/(1-kap),uu/uu.max(),c=c,ls=ls,label=r'$\kappa=%.2f$'%kap)
ax[1].plot([0,.5,1],[0,1,0],alpha=0)
s=np.linspace(0,1,100); ax[1].plot(s,4*s*(1-s),'0.5',lw=0.8,label='parabola'); ax[1].set_xlabel('$(r-R_1)/(R_2-R_1)$'); ax[1].set_ylabel('$u/u_{max}$'); ax[1].legend()
fig.tight_layout(); fs.save(fig,'ch24_more5_annulus',params=dict(G=G,mu=mu,R1=R1,R2=R2))
# ---- Q4 startup Poiseuille
h=5e-3; nu=1e-6; rho=1000.; Gp=0.1; mu=rho*nu
uinf=Gp*h**2/(2*mu); print('Q4 uinf',uinf,'T=4h^2/(pi^2 nu)',4*h**2/(np.pi**2*nu))
def series(y,t,N=400):
    n=np.arange(1,N+1); lam=(2*n-1)*np.pi/2
    return uinf*(1-y**2/h**2 - 0*y) - uinf*np.sum(((-1)**(n+1)*32/np.pi**3/(2*n-1)**3*np.cos(lam*y/h)*np.exp(-lam**2*nu*t/h**2)))
def uc(t,N=200):
    n=np.arange(1,N+1); lam=(2*n-1)*np.pi/2
    return uinf*(1-np.sum((-1)**(n+1)*32/np.pi**3/(2*n-1)**3*np.exp(-lam**2*nu*t/h**2)))
# FD check
ny=201; y=np.linspace(0,h,ny); dy=y[1]-y[0]; dt=0.2*dy**2/nu*0.5; U=np.zeros(ny); tt=0; out={}
times=[1,5,20,60]; tc=[];uc_fd=[]; k=0; tend=100
nst=int(tend/dt); rec=np.unique(np.linspace(0,nst,400).astype(int))
for s_ in range(nst+1):
    if s_ in rec: tc.append(s_*dt); uc_fd.append(U[0])
    tcur=s_*dt
    for ti in times:
        if abs(tcur-ti)<dt/2: out[ti]=U.copy()
    Un=U.copy(); Un[1:-1]=U[1:-1]+dt*(nu*(U[2:]-2*U[1:-1]+U[:-2])/dy**2+Gp/rho); Un[0]=U[1]*0+Un[1]*0+ (U[0]+dt*(nu*2*(U[1]-U[0])/dy**2+Gp/rho)); Un[-1]=0; U=Un
tc=np.array(tc); uc_fd=np.array(uc_fd); ex=np.array([uc(t_) for t_ in tc])
print(' FD vs series max rel err (t>0.5)',np.max(np.abs(uc_fd-ex)[tc>0.5]/uinf))
T99=4*h**2/(np.pi**2*nu)*np.log(32/np.pi**3/0.01); print(' T99 asym',T99)
tt_=np.linspace(0.5,200,40000); u99=np.array([uc(t_)for t_ in tt_[::40]]); print(' T99 numeric',tt_[::40][np.argmax(u99>0.99*uinf)], 'early check uc(1)/(Gp t/rho)',uc(0.5)/(Gp*0.5/rho),uc(5)/(Gp*5/rho),'t_half',tt_[::40][np.argmax(u99>0.5*uinf)])
for t_ in [1,5,20,60,100]: print('  t',t_,'uc/uinf',uc(t_)/uinf,'sqrt(nu t) mm',np.sqrt(nu*t_)*1e3)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for ti,c,ls in [(1,'k','-'),(5,'r','--'),(20,'b','-.'),(60,'c',':')]:
    ax[0].plot(y*1e3,out[ti]/uinf,c=c,ls=ls,label='$t=%d$ s'%ti)
ax[0].plot(y*1e3,1-y**2/h**2,'0.5',lw=0.8,label='steady'); ax[0].set_xlabel('$y$ (mm), $y=0$ is the centreline'); ax[0].set_ylabel('$u/u_\\infty$'); ax[0].legend()
ax[1].plot(tc,ex/uinf,'k-',label='series'); ax[1].plot(tc[::12],uc_fd[::12]/uinf,'ro',ms=3,label='finite differences')
ax[1].plot(tc,np.minimum(Gp*tc/rho/uinf,1.2),'b--',label='$Gt/\\rho$'); ax[1].plot(tc[tc>20],1-32/np.pi**3*np.exp(-np.pi**2*nu*tc[tc>20]/(4*h**2)),'c:',lw=2,label='first mode')
ax[1].set_ylim(0,1.1); ax[1].set_xlabel('$t$ (s)'); ax[1].set_ylabel('$u_c/u_\\infty$'); ax[1].legend(loc='lower right')
fig.tight_layout(); fs.save(fig,'ch24_more5_startup',params=dict(h=h,nu=nu,G=Gp))
