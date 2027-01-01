"""ch26 round 6: Thwaites/von Mises separation on a cylinder, pump-pipe operating point, Taylor-Aris dispersion, viscous gravity current, momentum diffusion, laminar vs turbulent pipe."""
import numpy as np, figstyle as fs
from scipy.integrate import solve_ivp, quad, solve_bvp
from scipy.optimize import brentq
from scipy.special import erfc, gamma as Gam
from scipy.linalg import solve_banded
plt = fs.plt
def pm(s): print(s, flush=True)
g=9.81
# ---- A cylinder: Thwaites and von Mises marching
pm('--- A cylinder')
I=lambda p: 8/15-np.cos(p)+2/3*np.cos(p)**3-np.cos(p)**5/5
lam=lambda p: 0.45*I(p)*np.cos(p)/np.sin(p)**6
ps=brentq(lambda p:lam(p)+0.09,1.0,3.0); pm('Thwaites separation angle %.3f deg (lambda=-0.09); lambda(0+)=%.4f'%(np.degrees(ps),0.45/6*2/2*1))
pm('lambda at 60,90,100 deg: %.4f %.4f %.4f'%tuple(lam(np.radians(a)) for a in [60,90,100]))
# theta^2/(nu R/U) = 0.45 I/(2 sin^6)
th2=lambda p: 0.45*I(p)/(2*np.sin(p)**6)
l_=lambda L: (L+0.09)**0.62   # Thwaites shear correlation (White)
for a in [30,60,90,100]:
    p=np.radians(a); pm('phi=%d deg: theta/R*sqrt(Re)=%.4f ; lambda=%.4f ; Cf*sqrt(Re)-like: tau_w R/(mu U)/sqrt(Re)=%.4f'%(a,np.sqrt(th2(p)),lam(p),(l_(lam(p))*2*np.sin(p)/np.sqrt(th2(p))) if lam(p)>-0.09 else 0))
# von Mises marching: w=u^2(x,psi); w_x = sqrt(w) w_psipsi + 2 Ue Ue'   (nu=R=U=1)
Npsi=1200; psimax=8.0; psi=np.linspace(0,psimax,Npsi+1); dpsi=psi[1]-psi[0]
x0=0.02
Ue=lambda x:2*np.sin(x); dUe=lambda x:2*np.cos(x)
# start from near-stagnation similarity (Hiemenz): f'''+f f''+1-f'^2=0 with a=Ue'/x=2 -> scale
def hz(eta,y): return [y[1],y[2],-y[0]*y[2]-1+y[1]**2]
bv=solve_bvp(lambda e,y:np.array(hz(e,y)),lambda ya,yb:[ya[0],ya[1],yb[1]-1],np.linspace(0,8,200),np.zeros((3,200))+np.array([[0],[0.5],[0.3]]))
# u=Ue f'(eta), eta=y sqrt(a/nu), a=2 ; psi=sqrt(nu Ue x ...)-> use psi = x_scale*...: for Hiemenz psi = sqrt(nu a) * (Ue/a?) ; psi = sqrt(nu/a)*Ue * f(eta)... Ue=a x -> psi = x*sqrt(nu a) f(eta)
a_=2.0; x=x0; w=np.zeros(Npsi+1); fpsi=bv.sol(np.linspace(0,8,2000)); etag=np.linspace(0,8,2000)
psi_h=x*np.sqrt(a_)*fpsi[0]; w=np.interp(psi,psi_h,(Ue(x)*fpsi[1])**2,right=Ue(x)**2)
xs=[x]; wall=[]; 
def shear(w): return (-3*w[0]+4*w[1]-w[2])/(2*dpsi)   # w_psi at wall = 2 u_y
wall.append(shear(w)); dx=1e-3; sep=None
while x<np.pi*0.99:
    wn=w.copy()
    for it in range(3):
        c=np.sqrt(np.maximum(0.5*(w+wn),1e-12))*dx/dpsi**2
        ab=np.zeros((3,Npsi+1)); ab[1]=1+2*c; ab[0,1:]=-c[:-1]; ab[2,:-1]=-c[1:]
        rhs=w+2*Ue(x+dx)*dUe(x+dx)*dx
        ab[1,0]=1; ab[0,1]=0; rhs[0]=0; ab[1,-1]=1; ab[2,-2]=0; rhs[-1]=Ue(x+dx)**2
        wn=solve_banded((1,1),ab,rhs)
    w=wn; x+=dx; xs.append(x); s=shear(w); wall.append(s)
    if s<0.02*wall[0] or s<=0: sep=x; break
xs=np.array(xs); wall=np.array(wall); k=np.where(wall>0)[0]
# extrapolate zero crossing of wall^2 (Goldstein: tau ~ sqrt(xs-x))
sel=slice(max(len(xs)-60,0),len(xs)); pf=np.polyfit(xs[sel],wall[sel]**2,1); xsep=-pf[1]/pf[0]; pm('von Mises marching: last x=%.4f (%.2f deg), extrapolated separation (tau_w^2 -> 0) at %.2f deg'%(xs[-1],np.degrees(xs[-1]),np.degrees(xsep)))
tau_exact=wall/2  # u_y at wall (scaled by sqrt(Re) U/R)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); phi=np.linspace(0.02,np.pi-0.02,500)
ax[0].plot(np.degrees(phi),2*np.sin(phi),'k-',label='$U_e/U=2\\sin\\varphi$'); ax[0].set_xlabel('angle from the front stagnation point $\\varphi$ (deg)'); ax[0].set_ylabel('edge speed $U_e/U$'); ax[0].axvline(np.degrees(ps),color='r',ls='--',label='Thwaites separation'); ax[0].axvline(np.degrees(xsep),color='b',ls='-.',label='boundary-layer solution'); ax[0].legend(fontsize=7,loc='lower left'); ax[0].set_xlim(0,180)
pp=np.linspace(0.02,ps,200); tw_th=np.where(lam(pp)>-0.09,l_(lam(pp))*2*np.sin(pp)/np.sqrt(th2(pp)),0)  # tau_w R/(mu U sqrt(Re)) = l * Ue/(theta/R sqrt(Re))... 
ax[1].plot(np.degrees(pp),tw_th,'r--',label='Thwaites'); ax[1].plot(np.degrees(xs),tau_exact,'k-',label='numerical solution of the boundary-layer equations'); ax[1].set_xlabel('angle $\\varphi$ (deg)'); ax[1].set_ylabel('$\\tau_wR/(\\mu U\\sqrt{Re})$'); ax[1].set_xlim(0,120); ax[1].set_ylim(0,3); ax[1].legend(fontsize=7,loc='upper right'); fig.tight_layout(); fs.save(fig,'ch26_more6_cyl')
pm('tau at 30,60,90 deg: numerical %s  Thwaites %s'%(np.round([np.interp(np.radians(d),xs,tau_exact) for d in [30,60,90]],4),np.round([l_(lam(np.radians(d)))*2*np.sin(np.radians(d))/np.sqrt(th2(np.radians(d))) for d in [30,60,90]],4)))
# ---- B pump-pipe
pm('--- B pump')
rho=998.; nu=1.0e-6; D=0.1; Lp=200.; eps=0.046e-3; dz=15.; SK=5.; A=np.pi*D**2/4; H0=40.; kp=15000.; eta_p=0.7
def colebrook(Re):
    f=0.02
    for _ in range(60): f=(-2*np.log10(eps/D/3.7+2.51/(Re*np.sqrt(f))))**-2
    return f
haal=lambda Re:(-1.8*np.log10((eps/D/3.7)**1.11+6.9/Re))**-2
def Hsys(Q,fn=colebrook): v=Q/A; Re=v*D/nu; return dz+(fn(Re)*Lp/D+SK)*v**2/(2*g)
Hpump=lambda Q:H0-kp*Q**2
Qop=brentq(lambda Q:Hpump(Q)-Hsys(Q),1e-4,0.05); v=Qop/A; Re=v*D/nu; f=colebrook(Re); H=Hpump(Qop); pm('Q=%.5f m3/s = %.2f L/s, v=%.3f m/s, Re=%.3g, f=%.5f (Haaland %.5f), head %.3f m, power hydraulic %.2f kW, shaft %.2f kW'%(Qop,Qop*1e3,v,Re,f,haal(Re),H,rho*g*Qop*H/1e3,rho*g*Qop*H/eta_p/1e3))
Q2=brentq(lambda Q:Hpump(Q)-Hsys(Q,haal),1e-4,0.05); pm('with Haaland: Q=%.5f (%.3f%% different)'%(Q2,100*(Q2-Qop)/Qop))
Q3=brentq(lambda Q:Hpump(Q)-(dz+(0.02*Lp/D+SK)*(Q/A)**2/(2*g)),1e-4,0.05); pm('with constant f=0.02: Q=%.5f (%.2f%% different)'%(Q3,100*(Q3-Qop)/Qop))
eps0=eps; eps=2*eps0; Q4=brentq(lambda Q:Hpump(Q)-Hsys(Q),1e-4,0.05); pm('roughness doubled: Q=%.5f (%.2f%%)'%(Q4,100*(Q4-Qop)/Qop)); eps=eps0
D0=D; D=1.1*D0; A=np.pi*D**2/4; Q5=brentq(lambda Q:Hpump(Q)-Hsys(Q),1e-4,0.05); pm('diameter +10%%: Q=%.5f (%.2f%%)'%(Q5,100*(Q5-Qop)/Qop)); D=D0; A=np.pi*D**2/4
pm('fractions of the head at the operating point: static %.1f%%, friction %.1f%%, minor %.1f%%'%(100*dz/H,100*f*Lp/D*v**2/(2*g)/H,100*SK*v**2/(2*g)/H))
Qg=np.linspace(0,0.04,200); fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.plot(Qg*1e3,Hpump(Qg),'k-',label='pump $H_0-kQ^2$'); ax.plot(Qg*1e3,[Hsys(max(q,1e-6)) for q in Qg],'r--',label='system, $\\varepsilon=0.046$ mm')
eps=2*eps0; ax.plot(Qg*1e3,[Hsys(max(q,1e-6)) for q in Qg],'b-.',label='system, $2\\varepsilon$'); eps=eps0
ax.plot([Qop*1e3],[H],'ko'); ax.axhline(dz,color='c',ls=':',label='static lift'); ax.set_xlabel('flow rate $Q$ (L/s)'); ax.set_ylabel('head (m)'); ax.set_ylim(0,45); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch26_more6_pump')
# ---- C Taylor-Aris
pm('--- C Taylor-Aris'); 
import sympy as sp
s_=sp.symbols('s',positive=True)
# pipe: u'/U = 1-2 s^2 (s=r/a); c1_r ~ r/2 - r^3/(2a^2)... solve (1/s)(s c1')'=1-2s^2
c1=sp.integrate(sp.integrate((1-2*s_**2)*s_,s_)/s_,s_); avg=sp.integrate((1-2*s_**2)*c1*2*s_,(s_,0,1)); pm('pipe: <u\' c1> coefficient (in a^2 U^2 c0x/D) = %s -> D_eff-D = D Pe^2 * %s'%(avg,-avg))
ch1=sp.integrate(sp.integrate((1-3*s_**2)/2,s_),s_); avg2=sp.integrate((1-3*s_**2)/2*ch1,(s_,0,1)); pm('channel: coefficient = %s'%avg2)
D_=0.05; h_=1.0; rng=np.random.default_rng(11); Np=10000; res={}
for Pe in [5,10,20,40]:
    U_=Pe*D_/h_; dt=0.004; nst=int(150/dt); y=rng.uniform(-h_,h_,Np); xx=np.zeros(Np); sd=np.sqrt(2*D_*dt); tt=[]; var=[]
    for i in range(nst):
        xx+=1.5*U_*(1-(y/h_)**2)*dt+sd*rng.standard_normal(Np)*0  # advective part; molecular x-diffusion added below
        xx+=sd*rng.standard_normal(Np); y+=sd*rng.standard_normal(Np); y=np.where(y>h_,2*h_-y,y); y=np.where(y<-h_,-2*h_-y,y)
        if i%250==249: tt.append((i+1)*dt); var.append(xx.var())
    tt=np.array(tt); var=np.array(var); m=tt>60; sl=np.polyfit(tt[m],var[m],1)[0]/2; Dth=D_*(1+2/105*Pe**2); res[Pe]=(sl,Dth,tt,var); pm('Pe=%d: D_eff simulated %.4f, theory D(1+2Pe^2/105)=%.4f (ratio %.3f), molecular D=%.3f'%(Pe,sl,Dth,sl/Dth,D_))
a_p=0.5e-3; Ub=1e-3; Dm=1.5e-9; pm('example: Pe=%.3g, D_eff=a^2 U^2/(48 D)=%.3g m2/s vs D=%.3g (ratio %.3g); radial mixing time a^2/D=%.0f s'%(Ub*a_p/Dm,a_p**2*Ub**2/(48*Dm),Dm,a_p**2*Ub**2/(48*Dm)/Dm,a_p**2/Dm))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); cs=['k','r','b','g']
for (Pe,(sl,Dth,tt,var)),c,ls in zip(res.items(),cs,['-','--','-.',':']): ax[0].plot(tt,var,color=c,ls=ls,label='$Pe=%d$'%Pe)
ax[0].set_xlabel('time $t$ ($h^2/D=20$)'); ax[0].set_ylabel('streamwise variance $\\sigma_x^2$ ($h^2$)'); ax[0].legend(fontsize=8)
P=np.array(list(res.keys())); ax[1].plot(P,[res[p][0]/D_ for p in P],'ko',label='simulation'); pe=np.linspace(0,45,100); ax[1].plot(pe,1+2/105*pe**2,'r--',label='$1+2Pe^2/105$'); ax[1].set_xlabel('Peclet number $Pe=\\bar U h/D$'); ax[1].set_ylabel('$D_{\\rm eff}/D$'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch26_more6_taylor',params=dict(D=D_,h=h_,N=Np))
# ---- D gravity current
pm('--- D gravity current'); Nx=1200; Lx=6.0; dx=Lx/Nx; xc=(np.arange(Nx)+0.5)*dx; V=1.0  # half domain: total volume 2*V_half -> use V_total=1 => half volume 0.5
w0=0.05; h=np.exp(-(xc/w0)**2); h*=0.5/(h.sum()*dx)
t=0.; snaps={}; targ=[0.5,2,10,50,200]; ti=0; frontx=[]; ft=[]
while t<200:
    hf=0.5*(h[1:]+h[:-1]); q=-hf**3*(h[1:]-h[:-1])/dx; q=np.r_[0.,q,0.]
    dt=0.2*dx**2/(h.max()**3+1e-12)/1.0; dt=min(dt,0.5); h=np.maximum(h-dt*(q[1:]-q[:-1])/dx,0); t+=dt
    if ti<len(targ) and t>=targ[ti]: snaps[targ[ti]]=h.copy(); ti+=1
    if int(t*50)!=int((t-dt)*50) and t>0.5: i=np.where(h>1e-3*h.max())[0][-1]; frontx.append(xc[i]); ft.append(t)
ft=np.array(ft); frontx=np.array(frontx); m=ft>5; sl=np.polyfit(np.log(ft[m]),np.log(frontx[m]),1)[0]; pm('front exponent %.4f (theory 0.2)'%sl)
Ibeta=quad(lambda s:(1-s**2)**(1/3),-1,1)[0]; xiN=(1.0/(0.3**(1/3)*Ibeta))**0.6   # total volume 1 (both sides)
pm('integral I=%.5f ; xi_N(V=1 total)=%.4f ; front x_N = %.4f (kappa t)^(1/5) per side with V=1 total volume'%(Ibeta,xiN,xiN))
for tg in [10,50,200]:
    hh=snaps[tg]; idx=np.where(hh>1e-3*hh.max())[0][-1]; Hs=(0.3*np.maximum(xiN**2*tg**0.4-xc**2,0))**(1/3)*tg**-0.2/ (1) 
    pm('t=%g: simulated front(1e-3 hmax) %.4f ; similarity xN=%.4f ; peak h %.4f vs similarity %.4f'%(tg,xc[idx],xiN*tg**0.2,hh.max(),(0.3*xiN**2)**(1/3)*tg**-0.2))
nu_=1e-2; Vt=2e-4; tt_=60.; c_=xiN*(1.0)**0  # generic: x_N = xi_N(V_tot)=...; physical: x_N=(V_tot^3 g t/(3nu))^(1/5) * 1/(0.3^(1/3) I)^(3/5)
xN=(Vt**3*g*tt_/(3*nu_))**0.2*(1/(0.3**(1/3)*Ibeta))**0.6; hpk=(0.3)**(1/3)*(xN**2)**(1/3)*0+ (0.3*xN**2)**(1/3)*(1) 
pm('physical example nu=%.0e V=%.1e m2 t=%g s: front half-length x_N=%.4f m ; peak thickness (0.3 xN^2)^(1/3)... %.4f m'%(nu_,Vt,tt_,xN,0))
# thickness: h = (3 nu/(g t))^(1/3)*(0.3 (xN^2-x^2))^(1/3) ... compute via scaling: h = (kappa t)^(-1/5) H, H^3=0.3(xi_N^2 - xi^2) with V=Vt^{..}
kap=g/(3*nu_); Hpk=(kap*tt_)**-0.2*Vt**0.4*(0.3*xiN**2/Vt**(6/5)*Vt**(6/5))**(1/3)  # placeholder, recomputed below
# dimensional similarity: h = V^{2/5}(kap t)^{-1/5} Hhat(x/(V^{3/5}(kap t)^{1/5}))  with Hhat^3=0.3(xiN^2-xi^2), xiN=(0.3^{1/3} I)^{-3/5}
Hhat0=(0.3*xiN**2)**(1/3); hpk=Vt**0.4*(kap*tt_)**-0.2*Hhat0; xN2=Vt**0.6*(kap*tt_)**0.2*xiN; u_front=0.2*xN2/tt_
pm('dimensional: x_N=%.4f m, peak h=%.4f m, front speed %.4f m/s, Re=u h/nu=%.2e, h/x=%.3f'%(xN2,hpk,u_front,u_front*hpk/nu_,hpk/xN2))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); xi=np.linspace(0,1.3*xiN,400)
for tg,c,ls in zip([10,50,200],['k','r','b'],['-','--','-.']):
    hh=snaps[tg]; ax[0].plot(xc/tg**0.2,hh*tg**0.2,color=c,ls=ls,label='$t=%g$'%tg)
ax[0].plot(xi,(0.3*np.maximum(xiN**2-xi**2,0))**(1/3),'g:',lw=2,label='similarity solution'); ax[0].set_xlim(0,1.3*xiN); ax[0].set_xlabel('$x/t^{1/5}$'); ax[0].set_ylabel('$h\\,t^{1/5}$'); ax[0].legend(fontsize=8)
ax[1].loglog(ft,frontx,'k-',label='simulated front'); ax[1].loglog(ft,xiN*ft**0.2,'r--',label='$\\xi_Nt^{1/5}$'); ax[1].set_xlabel('time $t$ (dimensionless)'); ax[1].set_ylabel('front position $x_N$'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch26_more6_gravcur')
# ---- E momentum diffusion
pm('--- E nu'); 
for name,mu,r_ in [('air',1.8e-5,1.2),('water',1.0e-3,998.)]:
    nu_=mu/r_; pm('%s: mu=%.2e rho=%.1f nu=%.3e m2/s; sqrt(nu t) at 1 s: %.2f mm; L^2/nu for L=0.1 m: %.0f s; Stokes layer sqrt(2nu/omega) at 50 Hz: %.3f mm'%(name,mu,r_,nu_,1e3*np.sqrt(nu_),0.01/nu_,1e3*np.sqrt(2*nu_/(2*np.pi*50))))
nua=1.8e-5/1.2; nuw=1.0e-3/998.; pm('nu ratio air/water %.2f ; mu ratio water/air %.1f ; rho ratio %.0f'%(nua/nuw,1e-3/1.8e-5,998/1.2))
for y in [1e-3,5e-3,1e-2]: pm('Stokes first problem at t=1 s, y=%g mm: u/U air %.4f water %.4f'%(y*1e3,erfc(y/(2*np.sqrt(nua))),erfc(y/(2*np.sqrt(nuw)))))
yy=np.linspace(0,0.03,300); fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(erfc(yy/(2*np.sqrt(nua*1.))),yy*1e3,'k-',label='air, $t=1$ s'); ax[0].plot(erfc(yy/(2*np.sqrt(nuw*1.))),yy*1e3,'r--',label='water, $t=1$ s'); ax[0].plot(erfc(yy/(2*np.sqrt(nua*10.))),yy*1e3,'b-.',label='air, $t=10$ s'); ax[0].set_xlabel('$u/U$'); ax[0].set_ylabel('distance from the plate (mm)'); ax[0].legend(fontsize=8)
tg=np.logspace(-3,3,100); ax[1].loglog(tg,np.sqrt(nua*tg)*1e3,'k-',label='air'); ax[1].loglog(tg,np.sqrt(nuw*tg)*1e3,'r--',label='water'); ax[1].set_xlabel('time $t$ (s)'); ax[1].set_ylabel('diffusion length $\\sqrt{\\nu t}$ (mm)'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch26_more6_nu')
# ---- F pipe profiles
pm('--- F pipe'); Dp=0.02; Ub=0.5; Re=Ub*Dp/nuw; f_t=0.316*Re**-0.25; f_l=64/Re; tau_t=f_t*998*Ub**2/8; tau_l=f_l*998*Ub**2/8; ut=np.sqrt(tau_t/998)
pm('Re=%.0f f_turb=%.5f f_lam=%.5f tau turb=%.4f Pa, hypothetical laminar %.4f Pa (ratio %.2f); u_tau=%.4f m/s; 5nu/u_tau=%.3f mm; dp/dx turb=%.1f Pa/m'%(Re,f_t,f_l,tau_t,tau_l,tau_t/tau_l,ut,5*nuw/ut*1e3,4*tau_t/Dp))
n=7; pm('1/7 law: Umax/Ubar=%.4f (formula (n+1)(2n+1)/(2n^2)); numeric %.4f'%((n+1)*(2*n+1)/(2*n*n),1/(2*quad(lambda r:r*(1-r)**(1/n),0,1)[0])))
pm('log-law estimate Uc/Ub=1+3.75 sqrt(f/8)=%.4f'%(1+3.75*np.sqrt(f_t/8)))
r=np.linspace(0,1,300); fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); ax[0].plot((1-r**2)/1.0*0.5,r,'k-',label='laminar: $u/\\bar U$'.replace('(1-r**2)','')) if False else None
ax[0].plot(2*(1-r**2),r,'k-',label='laminar, parabola'); ax[0].plot(1.2245*(1-r)**(1/7),r,'r--',label='turbulent, $1/7$ power law'); ax[0].set_xlabel('$u/\\bar U$'); ax[0].set_ylabel('$r/R$'); ax[0].legend(fontsize=8,loc='lower left')
Rg=np.logspace(2.5,5,100); ax[1].loglog(Rg[Rg<2300],64/Rg[Rg<2300],'k-',label='laminar $64/Re$'); ax[1].loglog(Rg[Rg>3000],0.316*Rg[Rg>3000]**-0.25,'r--',label='Blasius $0.316\\,Re^{-1/4}$'); ax[1].loglog(Rg[Rg>2300],64/Rg[Rg>2300],'k:',label='laminar (unstable)'); ax[1].set_xlabel('$Re$'); ax[1].set_ylabel('Darcy friction factor $f$'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch26_more6_pipe')
