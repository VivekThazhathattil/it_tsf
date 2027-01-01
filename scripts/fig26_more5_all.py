import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, quad
from scipy.linalg import solve_banded
import scipy.sparse as sp, scipy.sparse.linalg as sla
# ---- Q1 friction coefficient conventions
Re=np.logspace(2.5,5,300); fl=64/Re; fb=0.3164*Re**-0.25
Red=np.logspace(2.5,3.36,50)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ml=Re<2300; mt=Re>4000
ax[0].loglog(Re[ml],fl[ml],'k-',label='Darcy $f$ (laminar $64/Re_D$)'); ax[0].loglog(Re[mt],fb[mt],'r--',label='Darcy $f$ (Blasius)')
ax[0].loglog(Re[ml],fl[ml]/4,'b-.',label='Fanning $C_f=f/4$'); ax[0].loglog(Re[mt],fb[mt]/4,'c:',label='$C_f=f/4$ (Blasius)')
ax[0].set_xlabel('$Re_D=U_bD/\\nu$'); ax[0].set_ylabel('friction coefficient'); ax[0].legend(fontsize=7,loc='upper right')
ax[1].loglog(Re[ml],np.sqrt(fl[ml]/8),'k-'); ax[1].loglog(Re[mt],np.sqrt(fb[mt]/8),'r--'); ax[1].set_xlabel('$Re_D$'); ax[1].set_ylabel('$u_\\tau/U_b=\\sqrt{f/8}$')
fig.tight_layout(); fs.save(fig,'ch26_more5_cf',params={})
rho,nu=1000.,1e-6
for D,Ub,lab in [(0.01,0.1,'lam'),(0.05,1.0,'turb')]:
    ReD=Ub*D/nu; f=64/ReD if lab=='lam' else 0.3164*ReD**-0.25; tau=f/8*rho*Ub**2
    print('Q1',lab,'Re',ReD,'f',f,'Cf',f/4,'tau',tau,'utau',np.sqrt(tau/rho),'dp/L',4*tau/D, 'utau/Ub',np.sqrt(f/8))
Rex=5e5; print(' plate Cf',0.664/np.sqrt(Rex),'mean',1.328/np.sqrt(Rex), 'tau at U=1 m/s', 0.664/np.sqrt(Rex)*0.5*1000)
# ---- Q2 spin coating
nu=1e-4; h0=100e-6; Om=2*np.pi*3000/60
hf=lambda t,Om,h0:h0/np.sqrt(1+4*Om**2*h0**2*t/(3*nu))
sol=solve_ivp(lambda t,h:-2*Om**2*h**3/(3*nu),[0,60],[h0],rtol=1e-10,atol=1e-14,dense_output=True)
for t in [0.1,1,10,60]: print('Q2 t',t,'h formula um',hf(t,Om,h0)*1e6,'ode',sol.sol(t)[0]*1e6,'asymp',np.sqrt(3*nu/(4*Om**2*t))*1e6)
print(' t* ',3*nu/(4*Om**2*h0**2),' Om',Om,' u_r max at r=5cm',Om**2*0.05*h0**2/(2*nu), 'Re_film',Om**2*0.05*h0**3/(nu*nu))
print(' t for 10um',(h0**2/(10e-6)**2-1)*3*nu/(4*Om**2*h0**2), 'h(60s) for 1000rpm',hf(60,2*np.pi*1000/60,h0)*1e6, '2000',hf(60,2*np.pi*2000/60,h0)*1e6,'4000',hf(60,2*np.pi*4000/60,h0)*1e6)
t=np.logspace(-2,2,300); fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for h0_,c,ls in [(200e-6,'k','-'),(100e-6,'r','--'),(50e-6,'b','-.')]: ax[0].loglog(t,hf(t,Om,h0_)*1e6,c=c,ls=ls,label='$h_0=%d\\ \\mu$m'%(h0_*1e6))
ax[0].loglog(t[t>1],np.sqrt(3*nu/(4*Om**2*t[t>1]))*1e6,'g:',lw=2,label='$t^{-1/2}$ limit'); ax[0].set_xlabel('$t$ (s)'); ax[0].set_ylabel('film thickness $h$ ($\\mu$m)'); ax[0].legend(fontsize=8)
rpm=np.linspace(500,5000,100)
for tt,c,ls in [(10,'k','-'),(30,'r','--'),(60,'b','-.')]: ax[1].loglog(rpm,hf(tt,rpm*2*np.pi/60,h0)*1e6,c=c,ls=ls,label='$t=%d$ s'%tt)
ax[1].set_xlabel('spin speed (rpm)'); ax[1].set_ylabel('$h$ ($\\mu$m)'); ax[1].legend()
fig.tight_layout(); fs.save(fig,'ch26_more5_spin',params=dict(nu=nu,h0=h0,Om=Om))
# ---- Q3 hydraulic diameter laminar fRe
def fre_rect(ar,n=120):
    # rectangle width ar (x), height 1 (y): solve lap u=-1, u=0 on boundary; fRe=2 Dh^2/ubar
    nx=int(n*max(ar,1)) ; ny=int(n*max(1/ar,1)); hx=ar/(nx+1); hy=1/(ny+1)
    Tx=sp.diags([1,-2,1],[-1,0,1],shape=(nx,nx))/hx**2; Ty=sp.diags([1,-2,1],[-1,0,1],shape=(ny,ny))/hy**2
    A=sp.kron(sp.eye(ny),Tx)+sp.kron(Ty,sp.eye(nx)); u=sla.spsolve(A.tocsc(),-np.ones(nx*ny)); ub=u.sum()*hx*hy/ar
    Dh=4*ar/(2*(ar+1)); return 2*Dh**2/ub
print('Q3 square',fre_rect(1.0,150),'ar 0.5',fre_rect(0.5,150),'ar 0.1',fre_rect(0.1,150))
def fre_ann(k):
    f=lambda r:(1-r**2)-(1-k**2)*np.log(1/r)/np.log(1/k)
    Q=quad(lambda r:2*np.pi*r*f(r),k,1)[0]; ub=Q/(np.pi*(1-k**2)); Dh=2*(1-k)
    # normalised: lap u=-1 -> u=f/4
    return 2*Dh**2/(ub/4)
print(' annulus',[(k,round(fre_ann(k),2)) for k in [0.01,0.1,0.5,0.9,0.99]])
ars=np.array([1,0.8,0.6,0.5,0.4,0.3,0.2,0.1,0.05]); frs=[fre_rect(a_,100) for a_ in ars]; print(' rect',list(zip(ars,np.round(frs,2))))
ks=np.linspace(0.01,0.99,60); fra=[fre_ann(k) for k in ks]
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(ars,frs,'ko-',ms=3,label='rectangle'); ax[0].axhline(64,c='r',ls='--',label='circle 64'); ax[0].axhline(96,c='b',ls='-.',label='plates 96'); ax[0].set_xlabel('aspect ratio short/long side'); ax[0].set_ylabel('$f\\,Re_{D_h}$ (laminar)'); ax[0].set_ylim(50,100); ax[0].legend(loc='center right',fontsize=8)
ax[1].plot(ks,fra,'k-'); ax[1].axhline(64,c='r',ls='--'); ax[1].axhline(96,c='b',ls='-.'); ax[1].set_xlabel('radius ratio $\\kappa=R_1/R_2$'); ax[1].set_ylabel('$f\\,Re_{D_h}$ (annulus)')
fig.tight_layout(); fs.save(fig,'ch26_more5_dh',params={})
# ---- Q4 marching Prandtl (von Mises, w=u^2)
def march(Ue,dUe,nu,psimax,xend,N=500,dxmax=2e-4,stop=True):
    s=np.linspace(0,1,N); psi=psimax*s**2; 
    w=np.full(N,Ue(0.0)**2); w[0]=0.; x=0.; xs=[];cf=[]; 
    while x<xend:
        dx=min(dxmax,max(1e-9,0.05*x)); xn=x+dx
        c=np.sqrt(np.maximum(w,0)); hm=psi[1:-1]-psi[:-2]; hp=psi[2:]-psi[1:-1]
        a=nu*c[1:-1]*2/(hm*(hm+hp)); cc=nu*c[1:-1]*2/(hp*(hm+hp)); b=-(a+cc)
        ab=np.zeros((3,N)); ab[1,:]=1.
        ab[1,1:-1]=1/dx-b; ab[0,2:]=-cc; ab[2,:-2]=-a
        rhs=np.zeros(N); rhs[1:-1]=w[1:-1]/dx+2*Ue(xn)*dUe(xn); rhs[0]=0; rhs[-1]=Ue(xn)**2
        w=solve_banded((1,1),ab,rhs); x=xn
        wp=(-3*w[0]+4*w[1]-w[2])/(psi[2]-psi[0]) if False else (w[1]-w[0])/(psi[1]-psi[0])
        xs.append(x); cf.append(nu*wp/Ue(0)**2*2 if False else nu*wp)
        if stop and wp<=1e-3*Ue(x)**2/ (np.sqrt(nu*max(x,1e-9))*1e3): break
    return np.array(xs),np.array(cf)
nu=1e-5
xs,cf=march(lambda x:1.0,lambda x:0.0,nu,0.02,1.0,stop=False)
cfx=cf*np.sqrt(xs/nu); i=np.searchsorted(xs,[0.01,0.1,1.0]).clip(max=len(xs)-1)
print('Q4 blasius Cf sqrt(Re_x) at x=0.01,0.1,1:',cfx[i],'(exact 0.664)')
for N in [250,500,1000]:
    xs_,cf_=march(lambda x:1.0,lambda x:0.0,nu,0.02,1.0,N=N,stop=False); print('  N',N,'Cf sqrtRe at x=1',(cf_*np.sqrt(xs_/nu))[-1])
res={}
for psimax in [0.03,0.06]:
  for dx in [4e-4,2e-4]:
    xh,ch=march(lambda x:1-x,lambda x:-1.0,nu,psimax,2.0,N=600,dxmax=dx,stop=False)
    # find last x with cf>0 before sign change
    ok=np.where(ch>0)[0]; neg=np.where(ch<=0)[0]; xsep=xh[neg[0]] if len(neg) else np.nan; res[(psimax,dx)]=xsep; print('  Howarth psimax',psimax,'dx',dx,'Cf=0 at x',xsep,'last x',xh[-1])
xh,ch=march(lambda x:1-x,lambda x:-1.0,nu,0.06,2.0,N=600,dxmax=2e-4,stop=False)
xl=np.linspace(0.0005,1.0,400)
# Thwaites for Ue=1-x: theta^2=0.45 nu Ue^-6 int Ue^5 dx, lambda=theta^2/nu*Ue'
th2=lambda x:0.45*nu*(1-x)**-6*((1-(1-x)**6)/6); lam=lambda x:th2(x)/nu*(-1)
xt=brentq=None
from scipy.optimize import brentq
xthw=brentq(lambda x:lam(x)+0.09,0.01,0.9); print('  Thwaites lambda=-0.09 at x',xthw,' with -0.082',brentq(lambda x:lam(x)+0.082,0.01,0.9))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
mk=xs>1e-6; ax[0].plot(xs[mk],cfx[mk],'k-'); ax[0].axhline(0.664,c='r',ls='--'); ax[0].set_xscale('log'); ax[0].set_xlabel('$x/L$'); ax[0].set_ylabel('$C_f\\sqrt{Re_x}$ (flat plate)'); ax[0].set_ylim(0,1.0)
m=ch>-1; ax[1].plot(xh[ch>0],ch[ch>0]*1e3*np.sqrt(1)*np.sqrt(nu)**0*1,'k-'); ax[1].set_xlim(0,1.0)
Ue_=lambda x:1-x; ax[1].plot(xh[ch>0],(ch/ (Ue_(xh)**2))[ch>0]*1e3*2*0+ (2*ch)[ch>0]*1e3,'k-',alpha=0)
ax[1].cla(); mm=(ch>0)&(xh<0.1215); ax[1].plot(xh[mm],ch[mm]*1e3,'k-',label='marching, $\\mathrm{Re}=10^5$')
ax[1].plot(xl,0.664*np.sqrt(nu/xl)*1e3,'b-.',label='Blasius, same $Re$'); ax[1].set_ylim(0,25); ax[1].set_xlabel('$x/L$'); ax[1].set_ylabel('$C_f\\times10^{3}$ (based on $U_0$)'); ax[1].set_xlim(0.0,0.3); 
ax[1].axvline(xthw,c='r',ls='--',label='Thwaites $\\lambda=-0.09$'); ax[1].legend(fontsize=8,loc='upper right')
fig.tight_layout(); fs.save(fig,'ch26_more5_march',params=dict(nu=nu))
print(' Howarth xh stop where first ch<=0, cf values near', [(float(x_),float(c_)) for x_,c_ in zip(xh[::500][:12],ch[::500][:12])])

for xq in [0.01,0.05,0.1,0.115,0.12]: print(' Howarth Cf*1e3 at',xq,ch[np.searchsorted(xh,xq)]*1e3, 'Blasius-equivalent', 0.664*np.sqrt(nu/xq)*1e3)
print(' Re=1e5 x=0.1 Cf sqrtRe',ch[np.searchsorted(xh,0.1)]*np.sqrt(1e5*0.1))
