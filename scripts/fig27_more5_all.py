import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.special import iv
from scipy.optimize import minimize_scalar
# ---- Q1 Rayleigh-Plateau
x=np.linspace(1e-4,1.5,2000)
s2=lambda x:x*iv(1,x)/iv(0,x)*(1-x**2)
s=lambda x:np.sqrt(np.maximum(s2(x),0))
r=minimize_scalar(lambda x:-s(x),bounds=(0.3,0.9),method='bounded'); xm=r.x; sm=s(xm)
print('Q1 xm',xm,'smax',sm,'lambda/a',2*np.pi/xm,'drop r/a',(3*(2*np.pi/xm)/4)**(1/3),'long-wave slender s~ x(1-x^2)/sqrt(2)?',s(0.1),0.1*np.sqrt((1-0.01)/2))
print(' energy criterion lambda>',8*(3/4)**2,'a')
sig,rho,a=0.072,1000.,2e-3; sc=np.sqrt(sig/(rho*a**3)); print(' scale',sc,'smax',sm*sc,'efold ms',1e3/(sm*sc),'lambda mm',2*np.pi*a/xm*1e3)
for U in [0.5,1,2,4]: print('  U',U,'Lbreak m',U/(sm*sc)*np.log(1/1e-3), 'drops/s',U/(2*np.pi*a/xm))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(x,s(x),'k-'); ax[0].plot([xm],[sm],'ro'); ax[0].axvline(1,c='b',ls='--'); ax[0].set_xlabel('$ka$'); ax[0].set_ylabel(r'growth rate $s/\sqrt{\sigma/\rho a^3}$')
ax[0].text(0.05,0.1,'$ka=%.3f$\n$s=%.3f$'%(xm,sm),color='r',fontsize=8)
Uv=np.linspace(0.1,5,100)
for e0,c,ls in [(1e-4,'k','-'),(1e-3,'r','--'),(1e-2,'b','-.')]: ax[1].plot(Uv,Uv/(sm*sc)*np.log(1/e0),c=c,ls=ls,label=r'$\eta_0/a=10^{%d}$'%np.log10(e0))
ax[1].set_xlabel('jet speed $U$ (m/s)'); ax[1].set_ylabel('breakup length (m)'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch27_more5_plateau',params=dict(sigma=sig,rho=rho,a=a))
# ---- Q2 Saffman-Taylor
mu1,mu2,sg,b=0.1,1.8e-5,0.02,1e-3
def sk(k,U): return k*((mu1-mu2)*U-sg*b**2*k**2/12)/(mu1+mu2)
for U in [0.5e-3,1e-3,2e-3,4e-3]:
    kc=np.sqrt(12*(mu1-mu2)*U/(sg*b**2)); km=kc/np.sqrt(3); print('Q2 U',U,'kc',kc,'lam_c cm',200*np.pi/kc,'lam_m cm',200*np.pi/km,'smax',sk(km,U),'efold s',1/sk(km,U))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2)); k=np.linspace(0,600,500)
for U,c,ls in [(0.5e-3,'k','-'),(1e-3,'r','--'),(2e-3,'b','-.'),(4e-3,'c',':')]: ax[0].plot(k,sk(k,U),c=c,ls=ls,label='$U=%.1f$ mm/s'%(U*1e3))
ax[0].axhline(0,c='0.5',lw=0.8); ax[0].set_ylim(-0.4,0.5); ax[0].set_xlabel('wavenumber $k$ (1/m)'); ax[0].set_ylabel('growth rate $s$ (1/s)'); ax[0].legend(fontsize=8)
Uv=np.logspace(-4,-1.3,100); ax[1].loglog(Uv*1e3,200*np.pi/np.sqrt(12*mu1*Uv/(3*sg*b**2)),'k-',label='$\\lambda_m$ (fastest)'); ax[1].loglog(Uv*1e3,200*np.pi/np.sqrt(12*mu1*Uv/(sg*b**2)),'r--',label='$\\lambda_c$ (cut-off)')
ax[1].set_xlabel('interface speed $U$ (mm/s)'); ax[1].set_ylabel('wavelength (cm)'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch27_more5_saffman',params=dict(mu1=mu1,mu2=mu2,sigma=sg,b=b))
# ---- Q3 KS simulation (ETDRK4)
def ks(L,T,N=128,h=0.25,seed=0,lyap=False):
    k=2*np.pi/L*np.fft.fftfreq(N,1/N); Lk=k**2-k**4; E=np.exp(h*Lk); E2=np.exp(h*Lk/2); M=16
    rr=np.exp(1j*np.pi*(np.arange(1,M+1)-.5)/M); LR=h*Lk[:,None]+rr[None,:]
    Q=h*np.real(np.mean((np.exp(LR/2)-1)/LR,1)); f1=h*np.real(np.mean((-4-LR+np.exp(LR)*(4-3*LR+LR**2))/LR**3,1))
    f2=h*np.real(np.mean((2+LR+np.exp(LR)*(-2+LR))/LR**3,1)); f3=h*np.real(np.mean((-4-3*LR-LR**2+np.exp(LR)*(4-LR))/LR**3,1)); g=-0.5j*k
    Nf=lambda v:g*np.fft.fft(np.real(np.fft.ifft(v))**2)
    rng=np.random.default_rng(seed); u=1e-2*rng.standard_normal(N); v=np.fft.fft(u); nst=int(T/h)
    if lyap: d=1e-8; v2=v+np.fft.fft(d*rng.standard_normal(N)); sl=0.; nrm=np.linalg.norm(v2-v)
    out=[];en=[]
    def step(v):
        Nv=Nf(v); a=E2*v+Q*Nv; Na=Nf(a); b_=E2*v+Q*Na; Nb=Nf(b_); c=E2*a+Q*(2*Nb-Nv); Nc=Nf(c)
        vn=E*v+Nv*f1+2*(Na+Nb)*f2+Nc*f3; vn=np.fft.fft(np.real(np.fft.ifft(vn))); vn[N//2]=0; return vn
    for n in range(nst):
        v=step(v)
        if lyap:
            v2=step(v2); dd=np.linalg.norm(v2-v); (sl:=sl+np.log(dd/d)) if n*h>T/3 else None; v2=v+(v2-v)*(d/dd)
        if n%8==0: uu=np.real(np.fft.ifft(v)); out.append(uu); en.append(np.mean(uu**2))
    return np.array(out),np.array(en),(sl/(nst*h-T/3) if lyap else None), k
for L in [10,13,22,50]:
    uo,en,lam,_=ks(L,600 if L<50 else 400,lyap=True)
    print('Q4 L',L,'unstable modes',int(np.floor(L/(2*np.pi))),'mean u^2 (t>200)',np.mean(en[len(en)//3:]),'rms',np.sqrt(np.mean(en[len(en)//3:])),'std of energy',np.std(en[len(en)//3:]),'lyap',lam)
Lc=22.; uo,en,lam,kk=ks(Lc,400,lyap=False); print(' L=22 shape',uo.shape)
tt=np.arange(len(en))*8*0.25
fig,ax=plt.subplots(1,2,figsize=(7.4,3.4),gridspec_kw=dict(width_ratios=[1.3,1]))
im=ax[0].imshow(uo[len(tt)//2:].T,aspect='auto',origin='lower',extent=[tt[len(tt)//2],tt[-1],0,Lc],cmap='RdBu_r',vmin=-3,vmax=3); cb=fig.colorbar(im,ax=ax[0]); cb.set_label('$u$')
ax[0].set_xlabel('$t$'); ax[0].set_ylabel('$x$')
for L,c,ls in [(13,'k','-'),(22,'r','--'),(50,'b','-.')]:
    uo2,en2,_,_=ks(L,300 if L<50 else 300); ax[1].plot(np.arange(len(en2))*2.0,en2,c=c,ls=ls,label='$L=%d$'%L)
ax[1].set_xlabel('$t$'); ax[1].set_ylabel('$\\langle u^2\\rangle$'); ax[1].legend(fontsize=8); ax[1].set_xlim(0,300)
fig.tight_layout(); fs.save(fig,'ch27_more5_ks',params=dict(N=128,h=0.25))
# ---- Q4 Rayleigh discriminant
R1,R2=0.05,0.06; eta=R1/R2; O1=10.
r=np.linspace(R1,R2,200)
def Phi_tc(O2):
    A=(O2*R2**2-O1*R1**2)/(R2**2-R1**2); B=(O1-O2)*R1**2*R2**2/(R2**2-R1**2); G=A*r**2+B; return 4*A*G/r**2,G
print('Q5 eta',eta,'eta^2',eta**2,'Rayleigh line O2',eta**2*O1,'Gamma1',O1*R1**2)
for O2 in [0,3,eta**2*O1,8,-3]:
    P,G=Phi_tc(O2); print('  O2',O2,'Gamma(R1),Gamma(R2)',G[0],G[-1],'Phi min,max',P.min(),P.max(),'stable' if P.min()>=-1e-9 else 'unstable', 'Gamma=0 at', (r[np.where(np.diff(np.sign(G)))[0]] if np.any(np.diff(np.sign(G))) else None))
rv=np.linspace(0.01,3,400); Gam=1.0;rc=1.0
LO=lambda r,nt:Gam*(1-np.exp(-r**2/(4*nt))); nt=0.25
def dG2(Gf,r): e=1e-6; return (Gf(r+e)**2-Gf(r-e)**2)/(2*e)
Ra=np.where(rv<rc,Gam**2*rv**4/rc**4,Gam**2); 
PhiLO=dG2(lambda r:LO(r,nt),rv)/rv**3; PhiRank=np.where(rv<rc,4*(Gam/(2*np.pi*rc**2))**2*0+ 4*(1/rc**2)**2,0)
print(' LO min Phi',PhiLO.min(), 'Keplerian Gamma~sqrt(r): Phi',(1/1.0**3)*(1.0))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for O2,c,ls,lab in [(0,'k','-','$\\Omega_2=0$'),(eta**2*O1,'r','--','$\\Omega_2=\\eta^2\\Omega_1$'),(8,'b','-.','$\\Omega_2=8$'),(-3,'c',':','$\\Omega_2=-3$')]:
    P,G=Phi_tc(O2); ax[0].plot((r-R1)/(R2-R1),P,c=c,ls=ls,label=lab)
ax[0].axhline(0,c='0.5',lw=0.8); ax[0].set_xlabel('$(r-R_1)/(R_2-R_1)$'); ax[0].set_ylabel('$\\Phi=r^{-3}\\mathrm{d}\\Gamma^2/\\mathrm{d}r$ (s$^{-2}$)'); ax[0].legend(fontsize=7,loc='lower right')
ax[1].plot(rv,PhiLO/PhiLO.max(),'k-',label='Lamb--Oseen'); ax[1].plot(rv,np.where(rv<rc,1.0,0.0),'r--',label='Rankine'); ax[1].set_xlabel('$r/r_c$'); ax[1].set_ylabel('$\\Phi/\\Phi_{max}$'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch27_more5_rayleigh',params=dict(R1=R1,R2=R2,O1=O1))
