from figstyle import *
from scipy.optimize import brentq
g=1.4; rl,pl,rr,pr=1.,1.,.125,.1; cl=np.sqrt(g*pl/rl); cr=np.sqrt(g*pr/rr)
def fR(p):  # u*_R - u*_L function
    fl=2*cl/(g-1)*((p/pl)**((g-1)/(2*g))-1)
    A=2/((g+1)*rr);B=(g-1)/(g+1)*pr; fr=(p-pr)*np.sqrt(A/(p+B)); return fl+fr
ps=brentq(fR,pr,pl); us=2*cl/(g-1)*(1-(ps/pl)**((g-1)/(2*g)))*(-1)*(-1)
us=-2*cl/(g-1)*((ps/pl)**((g-1)/(2*g))-1)*(-1)*(-1); us=2*cl/(g-1)*(1-(ps/pl)**((g-1)/(2*g)))
rsl=rl*(ps/pl)**(1/g); rsr=rr*((ps/pr+(g-1)/(g+1))/((g-1)/(g+1)*ps/pr+1)); S=us*rsr/(rsr-rr)
print('p*',ps,'u*',us,'rho*L',rsl,'rho*R',rsr,'shock speed',S)
t=0.2; x=np.linspace(-.5,.5,1001); xi=x/t
rho=np.empty_like(x);u=np.empty_like(x);p=np.empty_like(x)
csl=cl*(ps/pl)**((g-1)/(2*g)); head=-cl; tail=us-csl
for i,s in enumerate(xi):
    if s<head: rho[i],u[i],p[i]=rl,0,pl
    elif s<tail:
        uu=2/(g+1)*(cl+s); c=cl-(g-1)/2*uu; u[i]=uu; rho[i]=rl*(c/cl)**(2/(g-1)); p[i]=pl*(c/cl)**(2*g/(g-1))
    elif s<us: rho[i],u[i],p[i]=rsl,us,ps
    elif s<S: rho[i],u[i],p[i]=rsr,us,ps
    else: rho[i],u[i],p[i]=rr,0,pr
def euler(N,scheme):
    xc=np.linspace(-.5,.5,N+1); xc=.5*(xc[1:]+xc[:-1]); h=1/N
    U=np.zeros((3,N)); r=np.where(xc<0,rl,rr); pp=np.where(xc<0,pl,pr); U[0]=r; U[2]=pp/(g-1)
    def F(U):
        r=U[0];v=U[1]/r;p=(g-1)*(U[2]-.5*r*v*v); return np.array([U[1],U[1]*v+p,(U[2]+p)*v]),np.abs(v)+np.sqrt(g*p/r)
    tt=0
    while tt<t-1e-12:
        f,a=F(U); dtt=min(0.4*h/a.max(),t-tt); tt+=dtt
        Up=np.pad(U,((0,0),(1,1)),mode='edge'); fp,ap=F(Up)
        if scheme=='rusanov':
            fi=.5*(fp[:,:-1]+fp[:,1:])-.5*np.maximum(ap[:-1],ap[1:])*(Up[:,1:]-Up[:,:-1]); U=U-dtt/h*(fi[:,1:]-fi[:,:-1])
        else:  # Richtmyer two-step Lax-Wendroff (no limiter)
            Um=.5*(Up[:,:-1]+Up[:,1:])-.5*dtt/h*(fp[:,1:]-fp[:,:-1]); fm,_=F(Um); U=U-dtt/h*(fm[:,1:]-fm[:,:-1])
    r=U[0];v=U[1]/r;p=(g-1)*(U[2]-.5*r*v*v); return xc,r,v,p
fig,ax=plt.subplots(1,3,figsize=(6.8,2.6)); 
xr,rr_,vr,pr_=euler(100,'rusanov'); xl,rl_,vl,pl_=euler(100,'lw')
for a,(q,qr,ql,n) in zip(ax,[(rho,rr_,rl_,r'$\rho$'),(u,vr,vl,r'$u$'),(p,pr_,pl_,r'$p$')]):
    a.plot(xr,qr,'r--',marker='o',ms=2,lw=.8); a.plot(xl,ql,'b-.',marker='s',ms=2,lw=.8); a.plot(x,q,'k',lw=1.0,zorder=5); a.set(xlabel='$x$',ylabel=n,xlim=(-.5,.5))
ax[0].legend(['Rusanov (1st order)','Richtmyer LW (no limiter)','exact'],fontsize=6,loc='lower left',handlelength=1.5)
fig.tight_layout(); save(fig,'ch15_sod',params={'N':100,'t':t,'gamma':g})
# ---- Pao spectra with SGS viscosity
a=1.5; k=np.logspace(-1,3,500); eps=1.; eta=1e-3; nu0=(eta**4*eps)**(1/3)
def pao(nu): return a*eps**(2/3)*k**(-5/3)*np.exp(-1.5*a*nu*eps**(-1/3)*k**(4/3))
fig,ax=plt.subplots(1,2,figsize=(6.8,3.0)); kc=20.
for nv,l,c,lab in [(nu0,'-','k','molecular $\\nu$ only (DNS)'),(1e-1*eps**(1/3)*kc**(-4/3),'--','r',r'weak $\nu_{SGS}$'),(3e-1*eps**(1/3)*kc**(-4/3),'-.','b',r'moderate $\nu_{SGS}$'),(1.0*eps**(1/3)*kc**(-4/3),':','m',r'strong $\nu_{SGS}$')]:
    ax[0].loglog(k,pao(nv),color=c,ls=l,label=lab); 
    kq=np.linspace(0,2*kc,200); ax[1].plot(kq/kc,np.exp(-nv*kq**2/(eps**(1/3)*kc**(2/3))),color=c,ls=l)
ax[0].axvline(kc,color='gray',lw=.7); ax[0].text(kc*1.1,1e-5,r'$k_c$',fontsize=9)
ax[0].set(xlabel='$k$ (units of $1/L$)',ylabel=r'$E(k)/(\varepsilon^{2/3}L^{5/3})$',ylim=(1e-12,10),xlim=(.1,1e3)); ax[0].legend(fontsize=6.5,loc='lower left')
ax[1].set(xlabel=r'$k/k_c$',ylabel=r'$\exp(-\nu k^2\tau_c)$',xlim=(0,2),ylim=(0,1.02))
fig.tight_layout(); save(fig,'ch15_sgs_spectra',params={'closure':'Pao','alpha':a})
# cusp: spectral eddy viscosity
x_=np.linspace(0.02,1.2,200)
nu_c=lambda q:1+34.5*np.exp(-3.03/q)
fig,ax=plt.subplots(figsize=(5.2,3.0))
ax.plot(x_,np.ones_like(x_),'k',label=r'Smagorinsky ($k$-independent)')
ax.plot(x_[x_<=1],nu_c(x_[x_<=1])/nu_c(1.),'r--',label=r'Kraichnan--Chollet--Lesieur cusp')
ax.plot(x_,np.clip((x_-0.5)/0.5,0,None)**2*1.0,'b-.',label=r'high-pass (VMS-type) viscosity, $k>k_c/2$')
ax.set(xlabel=r'$k/k_c$',ylabel=r'$\nu_{SGS}(k)/\nu_{SGS}(k_c)$',xlim=(0,1.2),ylim=(0,1.3)); ax.axvline(1,color='gray',lw=.7); ax.legend(fontsize=7,loc='lower left'); fig.tight_layout(); save(fig,'ch15_cusp')
# LES vs DNS compensated spectra (Pope model)
def pope(k,L,eta,eps=1.,C=1.5,nuext=None):
    fL=(k*L/np.sqrt((k*L)**2+6.78))**(5/3+2); fe=np.exp(-5.2*(((k*eta)**4+0.4**4)**.25-0.4)); return C*eps**(2/3)*k**(-5/3)*fL*fe
Leta=268.; eta=1.; L=Leta*eta; eps=1.; nu=(eta**4*eps)**(1/3)
fig,ax=plt.subplots(figsize=(5.2,3.3)); kk=np.logspace(np.log10(2*np.pi/L),np.log10(2),600)
ax.semilogy(kk*eta,(kk*eta)**(5/3)*pope(kk,L,eta)/1.5*0+pope(kk,L,eta)*kk**(5/3)/ (eps**(2/3)),'k',label=r'DNS $192^3$ (model)')
for N,l,c in [(32,'-','r'),(48,'--','b'),(64,'-.','m')]:
    kmax=N/3*2*np.pi/L; D=np.pi/kmax; kk2=kk[kk<=kmax]
    Cs=0.2; Sm=np.sqrt(1.5*1.5/ 1.5)*0+ (3*1.5/2)**.5*eps**(1/3)*kmax**(2/3); nut=(Cs*D)**2*Sm
    E=pope(kk2,L,eta)*np.exp(-1.5*1.5*nut*eps**(-1/3)*kk2**(4/3))*kk2**(5/3)
    ax.semilogy(kk2*eta,E,color=c,ls=l,label=r'LES $%d^3$ (model)'%N)
ax.set(xlabel=r'$k\eta$',ylabel=r'compensated spectrum $k^{5/3}E(k)/\varepsilon^{2/3}$',xlim=(0.02,2),ylim=(1e-4,3)); ax.set_xscale('log'); ax.legend(fontsize=7,loc='lower left'); fig.tight_layout(); save(fig,'ch15_les_spectra',params={'L/eta':Leta,'Cs':0.17})
