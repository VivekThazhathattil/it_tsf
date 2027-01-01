"""ch25 round 6: source-panel cylinder, seiche/sloshing, vortex in corner, wave refraction, tsunami shoaling, flat-plate transit times."""
import numpy as np, figstyle as fs
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import jnp_zeros
plt = fs.plt
def pm(s): print(s, flush=True)
g=9.81
# ---- A source-panel method for a 5:1 ellipse (exact solution known); flow along the major axis
pm('--- A panel'); gl_x,gl_w=np.polynomial.legendre.leggauss(8); ea,eb=1.0,0.2; Rr=(ea+eb)/2; c2=Rr*(ea-eb)/2
def panel(N):
    tt=np.linspace(0,2*np.pi,N+1); P=np.c_[ea*np.cos(tt),eb*np.sin(tt)]
    mid=(P[:-1]+P[1:])/2; d=P[1:]-P[:-1]; l=np.linalg.norm(d,axis=1); t=d/l[:,None]; n=np.c_[t[:,1],-t[:,0]]
    An=np.zeros((N,N)); At=np.zeros((N,N))
    for j in range(N):
        s=(gl_x+1)/2*l[j]; pts=P[j]+np.outer(s,t[j]); w=gl_w/2*l[j]
        for i in range(N):
            r=mid[i]-pts; r2=(r**2).sum(1); An[i,j]=np.sum(w*(r@n[i])/r2)/(2*np.pi); At[i,j]=np.sum(w*(r@t[i])/r2)/(2*np.pi)
        An[j,j]=0.5; At[j,j]=0.0
    tm=(tt[:-1]+tt[1:])/2; return mid,l,t,n,An,At,tm
def qexact(th): return np.abs(1-np.exp(-2j*th))/np.abs(1-(c2/Rr**2)*np.exp(-2j*th))
res=[]
for N in [16,32,64,128,256]:
    mid,l,t,n,An,At,tm=panel(N); lam=np.linalg.solve(An,-n[:,0]); Vt=t[:,0]+At@lam; cp=1-Vt**2; ce=1-qexact(tm)**2
    CD=-np.sum(cp*n[:,0]*l)/2; CL=-np.sum(cp*n[:,1]*l)/2; err=np.max(np.abs(cp-ce)); res.append((N,err)); pm('N=%3d max|Cp-exact|=%.3e  sum(lam*l)=%.2e  CD=%.2e CL=%.2e  max Cp(exact)=%.3f min Cp=%.3f'%(N,err,np.sum(lam*l),CD,CL,ce.max(),ce.min()))
slope=np.polyfit(np.log([r[0] for r in res]),np.log([r[1] for r in res]),1)[0]; pm('error slope %.3f'%slope)
mid,l,t,n,An,At,tm=panel(32); lam=np.linalg.solve(An,-n[:,0]); Vt=t[:,0]+At@lam; cp32=1-Vt**2
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); thf=np.linspace(0,2*np.pi,800)
ax[0].plot(ea*np.cos(thf)*0+np.degrees(thf),1-qexact(thf)**2,'k-',label='exact (Joukowski map)'); ax[0].plot(np.degrees(tm),cp32,'ro',ms=3,label='32 panels'); ax[0].set_xlabel('surface parameter $t$ (deg), $x=\\cos t$'); ax[0].set_ylabel('pressure coefficient $C_p$'); ax[0].legend(fontsize=8,loc='lower center'); ax[0].set_xlim(0,360); ax[0].set_ylim(-1.8,1.1)
Ns=np.array([r[0] for r in res]); es=np.array([r[1] for r in res]); ax[1].loglog(Ns,es,'ko-',ms=4,label='max $|C_p-C_{p,\\rm exact}|$'); ax[1].loglog(Ns,es[0]*(Ns/Ns[0])**-2.,'r--',label='slope $-2$'); ax[1].set_xlabel('number of panels $N$'); ax[1].set_ylabel('error'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch25_more6_panel')
# ---- B seiche / sloshing
pm('--- B seiche')
def om(k,h): return np.sqrt(g*k*np.tanh(k*h))
for name,L,h in [('pool',25.,2.),('harbour',500.,10.),('lake',20000.,50.)]:
    for n in [1,2]:
        k=n*np.pi/L; T_sw=2*L/(n*np.sqrt(g*h)); T_f=2*np.pi/om(k,h); pm('%s L=%g h=%g n=%d: T shallow %.3f s, full %.3f s, kh=%.4f, ratio %.5f'%(name,L,h,n,T_sw,T_f,k*h,T_f/T_sw))
xi=jnp_zeros(1,1)[0]; R=0.04; hc=0.06; w=np.sqrt(g*xi/R*np.tanh(xi*hc/R)); pm('cup: xi=%.4f omega=%.3f rad/s f=%.3f Hz  (shallow-water limit f=%.3f)'%(xi,w,w/2/np.pi,np.sqrt(g*hc)*xi/R/2/np.pi))
# 1D linear shallow water, staggered
Lp,hp,N_=25.,2.,200; dx=Lp/N_; xc=(np.arange(N_)+0.5)*dx; eta=0.01*np.cos(np.pi*xc/Lp); u=np.zeros(N_+1); c=np.sqrt(g*hp); dt=0.4*dx/c; ts=[];et=[]
t_=0.
for it in range(int(40/dt)):
    u[1:-1]-=dt*g*(eta[1:]-eta[:-1])/dx; eta-=dt*hp*(u[1:]-u[:-1])/dx; t_+=dt; ts.append(t_); et.append(eta[5])
ts=np.array(ts); et=np.array(et); sgn=np.where(np.diff(np.sign(et))!=0)[0]; zc=[ts[i]-et[i]*(ts[i+1]-ts[i])/(et[i+1]-et[i]) for i in sgn]; pm('shallow-water simulation: half-periods %s -> T=%.3f s (analytic %.3f)'%(np.round(np.diff(zc),3)[:3],2*np.mean(np.diff(zc)),2*Lp/c))
kh=np.linspace(0.01,3,300); fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); xx=np.linspace(0,1,200)
for n,cl,ls in [(1,'k','-'),(2,'r','--'),(3,'b','-.')]: ax[0].plot(xx,np.cos(n*np.pi*xx),color=cl,ls=ls,label='mode $n=%d$'%n)
ax[0].axhline(0,color='k',lw=0.4); ax[0].set_xlabel('position $x/L$'); ax[0].set_ylabel('surface elevation $\\eta/\\eta_0$'); ax[0].legend(fontsize=8,loc='lower left')
ax[1].plot(kh,np.sqrt(np.tanh(kh)/kh),'k-'); ax[1].axhline(1,color='r',ls='--'); ax[1].set_xlabel('$kh$ (wavenumber times depth)'); ax[1].set_ylabel('$\\omega/\\omega_{\\rm shallow}$'); ax[1].plot([0.2513],[np.sqrt(np.tanh(0.2513)/0.2513)],'bo',ms=4); fig.tight_layout(); fs.save(fig,'ch25_more6_seiche')
# ---- C vortex in a corner
pm('--- C corner'); Gam=0.5
def rhs(t,s): x,y=s; r2=x*x+y*y; return [Gam*x*x/(4*np.pi*y*r2),-Gam*y*y/(4*np.pi*x*r2)]
ev3=lambda t,s:s[0]-3.0; ev3.terminal=True; s0=[0.05,1.0]; inv=lambda s:1/s[0]**2+1/s[1]**2
sol=solve_ivp(rhs,[0,200],s0,rtol=1e-11,atol=1e-13,dense_output=True,max_step=0.05,events=ev3); I=np.array([inv(s) for s in sol.y.T]); pm('invariant 1/x^2+1/y^2: initial %.6f, max drift %.2e; reaches x=3 m at t=%.2f s; min distance to corner %.4f m; y there %.4f'%(I[0],np.max(np.abs(I-I[0])/I[0]),sol.t[-1],np.min(np.hypot(sol.y[0],sol.y[1])),sol.y[1][-1]))
pm('asymptote y -> 1/sqrt(c)=%.4f; initial speed along wall Gamma/(4 pi x)=%.3f m/s (full: %.3f); turning point x=y=sqrt(2/c)=%.4f'%(1/np.sqrt(I[0]),Gam/(4*np.pi*0.05),np.hypot(*rhs(0,s0)),np.sqrt(2/I[0])))
ev15=lambda t,s:s[0]-1.5; ev15.terminal=True; fig,ax=plt.subplots(figsize=(4.6,4.2))
for (x0,y0),cl,ls in [((0.05,1.0),'k','-'),((0.1,1.0),'r','--'),((0.2,1.0),'b','-.')]:
    s_=solve_ivp(rhs,[0,200],[x0,y0],rtol=1e-10,atol=1e-12,max_step=0.05,events=ev15); ax.plot(s_.y[0],s_.y[1],color=cl,ls=ls,label='start $(%.2f,%.1f)$ m'%(x0,y0))
    xs=np.linspace(0.02,1.5,300); c_=1/x0**2+1/y0**2; yy=1/np.sqrt(np.maximum(c_-1/xs**2,1e-9)); ax.plot(xs[c_-1/xs**2>1e-9][::12],yy[c_-1/xs**2>1e-9][::12],'.',color=cl,ms=3)
ax.set_xlim(0,1.5); ax.set_ylim(0,1.1); ax.set_xlabel('$x$ (m)'); ax.set_ylabel('$y$ (m)'); ax.legend(fontsize=8,loc='upper right'); ax.set_aspect('equal'); fig.tight_layout(); fs.save(fig,'ch25_more6_corner',params=dict(Gamma=Gam))
# ---- D refraction
pm('--- D refraction'); T=8.; w0=2*np.pi/T; a0=np.radians(30); H0=2.0
def kdisp(h): return brentq(lambda k:g*k*np.tanh(k*h)-w0**2,1e-6,50)
def cgf(k,h): n=0.5*(1+2*k*h/np.sinh(2*k*h)); return n*w0/k
k0=w0**2/g; c0=w0/k0; cg0=c0/2; L0=2*np.pi/k0; pm('deep: L0=%.2f m c0=%.3f m/s cg0=%.3f'%(L0,c0,cg0))
hs=np.array([100,50,20,10,5,3,2,1.5]); rows=[]
for h in hs:
    k=kdisp(h); c=w0/k; cg=cgf(k,h); al=np.arcsin(np.sin(a0)*c/c0); Ks=np.sqrt(cg0/cg); Kr=np.sqrt(np.cos(a0)/np.cos(al)); rows.append((h,2*np.pi/k,c,np.degrees(al),Ks,Kr,H0*Ks*Kr)); pm('h=%5.1f m L=%7.2f c=%6.3f angle=%6.2f deg Ks=%.4f Kr=%.4f H=%.3f m H/h=%.3f'%(h,*rows[-1][1:],rows[-1][6]/h))
hh=np.linspace(1.0,100,400); Hh=[]; Ah=[]
for h in hh:
    k=kdisp(h); c=w0/k; al=np.arcsin(np.sin(a0)*c/c0); Hh.append(H0*np.sqrt(cg0/cgf(k,h))*np.sqrt(np.cos(a0)/np.cos(al))); Ah.append(np.degrees(al))
Hh=np.array(Hh); hb=brentq(lambda h:H0*np.sqrt(cg0/cgf(kdisp(h),h))*np.sqrt(np.cos(a0)/np.cos(np.arcsin(np.sin(a0)*(w0/kdisp(h))/c0)))-0.78*h,1.0,10); pm('breaking depth from H=0.78 h: %.3f m'%hb)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); ax[0].plot(hh,Ah,'k-'); ax[0].set_xscale('log'); ax[0].invert_xaxis(); ax[0].set_xlabel('depth $h$ (m)'); ax[0].set_ylabel('wave angle (deg)')
ax[1].semilogx(hh,Hh/H0,'k-',label='$H/H_0=K_sK_r$'); ax[1].semilogx(hh,np.sqrt(cg0/np.array([cgf(kdisp(h),h) for h in hh])),'r--',label='shoaling $K_s$'); ax[1].semilogx(hh,Hh/H0/np.sqrt(cg0/np.array([cgf(kdisp(h),h) for h in hh])),'b-.',label='refraction $K_r$'); ax[1].invert_xaxis(); ax[1].set_xlabel('depth $h$ (m)'); ax[1].set_ylabel('height ratio'); ax[1].legend(fontsize=8,loc='upper left'); fig.tight_layout(); fs.save(fig,'ch25_more6_refr',params=dict(T=T,alpha0=30,H0=H0))
# ---- E tsunami
pm('--- E tsunami'); h0=4000.; Tt=1200.; c_=np.sqrt(g*h0); pm('c(4000)=%.2f m/s = %.1f km/h; wavelength %.1f km; kh=%.4f'%(c_,c_*3.6,c_*Tt/1e3,2*np.pi*h0/(c_*Tt)))
a0_=0.5
for h in [4000,1000,200,50,10,2]: 
    c_h=np.sqrt(g*h); A=a0_*(h0/h)**0.25; pm('h=%5g m: c=%.2f m/s (%.1f km/h) lambda=%.1f km  amp(Green)=%.3f m  horizontal speed u=A c/h=%.3f m/s'%(h,c_h,c_h*3.6,c_h*Tt/1e3,A,A*c_h/h))
# linear SW with a ramp: h from 100 to 4 m
Nx=6000; xmax=60000.; x=np.linspace(0,xmax,Nx+1); hb_=np.where(x<20000,100.,np.where(x<50000,100-(100-4)*(x-20000)/30000.,4.)); hu=hb_  # depth at u points
hc_=0.5*(hb_[1:]+hb_[:-1]); dx=x[1]-x[0]; xc=0.5*(x[1:]+x[:-1]); c100=np.sqrt(g*100); sig=1500.; eta=0.5*np.exp(-((xc-8000)/sig)**2); u=np.zeros(Nx+1); u[1:-1]=eta[:-1]*c100/100.*0+0  # rightward pulse: u=eta*c/h
u[1:-1]=0.5*(eta[1:]+eta[:-1])*c100/100.
dt=0.5*dx/c100; hsamp=[]; amp=[]; nsteps=int(5200/dt)
for it in range(nsteps):
    u[1:-1]-=dt*g*(eta[1:]-eta[:-1])/dx; u[0]=0;
    # open right boundary approx: radiation
    u[-1]=eta[-1]*np.sqrt(g/hb_[-1])
    eta-=dt*(hb_[1:]*u[1:]-hb_[:-1]*u[:-1])/dx
    if it%20==0: hsamp.append(eta.copy())
S=np.array(hsamp); pk=S.max(0); 
hh=np.linspace(10,100,100); sel=(xc>20000)&(xc<50000); 
for d in [50,20,10]:
    i=np.argmin(np.abs(hc_-d)); pm('depth %g: simulated amplitude ratio %.4f, Green (100/h)^(1/4) %.4f'%(d,pk[i]/0.5,(100/d)**0.25))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); ax[0].plot(hc_[sel],pk[sel]/0.5,'k-',label='linear shallow-water simulation'); ax[0].plot(hc_[sel],(100/hc_[sel])**0.25,'r--',label='Green: $(h_0/h)^{1/4}$'); ax[0].invert_xaxis(); ax[0].set_xlabel('local depth $h$ (m)'); ax[0].set_ylabel('amplitude / initial amplitude'); ax[0].legend(fontsize=8,loc='upper left')
hd=np.logspace(np.log10(2),np.log10(4000),100); ax[1].loglog(hd,np.sqrt(g*hd)*3.6,'k-'); ax[1].invert_xaxis(); ax[1].set_xlabel('depth $h$ (m)'); ax[1].set_ylabel('long-wave speed $\\sqrt{gh}$ (km/h)'); fig.tight_layout(); fs.save(fig,'ch25_more6_tsunami')
# ---- F flat plate transit times
pm('--- F lift transit'); a=0.25; al=np.radians(5); U=1.; Gm=4*np.pi*U*a*np.sin(al)
def Wp(z): return U*(np.exp(-1j*al)-a**2*np.exp(1j*al)/z**2)+1j*Gm/(2*np.pi*z)
def Wc(z): return U*(z*np.exp(-1j*al)+a**2*np.exp(1j*al)/z)+1j*Gm/(2*np.pi)*np.log(z)
def zp(z): return 1-a**2/z**2
th=np.linspace(1e-7,np.pi-1e-7,400001); zu=a*np.exp(1j*th); zl=a*np.exp(1j*(2*np.pi-th)); xs=2*a*np.cos(th)
qu=np.abs(Wp(zu))/np.abs(zp(zu)); ql=np.abs(Wp(zl))/np.abs(zp(zl)); dcp=(1-ql**2)-(1-qu**2)
CL=np.trapezoid(dcp*2*a*np.sin(th),th)/(4*a); pm('CL from pressure integral: %.5f ; 2 pi sin(alpha)=%.5f ; Kutta: q at TE upper %.4f lower %.4f'%(CL,2*np.pi*np.sin(al),qu[-1]*0+np.abs(Wp(a*np.exp(1j*1e-4)))/np.abs(zp(a*np.exp(1j*1e-4))),np.abs(Wp(a*np.exp(-1j*1e-4)))/np.abs(zp(a*np.exp(-1j*1e-4)))))
mid_u=np.interp(0.0,xs[::-1],qu[::-1]); mid_l=np.interp(0.0,xs[::-1],ql[::-1]); pm('speed at mid chord: upper %.4f U lower %.4f U'%(mid_u,mid_l))
def zeta_of(z):
    r=np.sqrt(z*z-4*a*a+0j); z1=(z+r)/2; z2=(z-r)/2; return z1 if abs(z1)>abs(z2) else z2
zst=a*np.exp(1j*np.arcsin(np.sin(al)*0+0))  # placeholder
# stagnation points: W'=0 -> zeta^2 - (i Gm/(2 pi U) e^{i al}) zeta - a^2 e^{2 i al}=0
bq=1j*Gm/(2*np.pi*U)*np.exp(1j*al); roots=np.roots([1,bq,-a**2*np.exp(2j*al)]); roots=[r for r in roots if abs(abs(r)-a)<1e-6]; pm('stagnation points on the cylinder at angles (deg): %s'%[round(np.degrees(np.angle(r)),3) for r in roots])
psis=Wc(roots[0]).imag
def yofpsi(psi): return brentq(lambda y:Wc(zeta_of(-2.0+1j*y)).imag-psi,-0.6,0.6)
def rhs2(t,s):
    zt=s[0]+1j*s[1]; v=np.conj(Wp(zt))/np.conj(zp(zt)); dzt=v/zp(zt); return [dzt.real,dzt.imag]
out={}; dpsi=0.01
ev=lambda t,s:((s[0]+1j*s[1])+a**2/(s[0]+1j*s[1])).real-2.0; ev.terminal=True
for sg in [1,-1]:
    y0=yofpsi(psis+sg*dpsi); zt0=zeta_of(-2.0+1j*y0); sol=solve_ivp(rhs2,[0,60],[zt0.real,zt0.imag],rtol=1e-10,atol=1e-12,events=ev,max_step=0.02); out[sg]=sol; pm('psi_s%+.2f: starts at y=%.4f, reaches x=+2c at t=%.4f c/U'%(sg*dpsi,y0,sol.t_events[0][0]))
dtt=out[-1].t_events[0][0]-out[1].t_events[0][0]; pm('particle over the top arrives earlier by %.4f c/U (%.2f%% of its passage time)'%(dtt,100*dtt/out[1].t_events[0][0]))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); ax[0].plot(xs+0.5,qu,'k-',label='upper surface'); ax[0].plot(xs+0.5,ql,'r--',label='lower surface'); ax[0].set_ylim(0,2.5); ax[0].set_xlim(0,1); ax[0].set_xlabel('$x/c$'); ax[0].set_ylabel('surface speed $q/U$'); ax[0].legend(fontsize=8)
for sg,cl,ls,lab in [(1,'k','-','over the top'),(-1,'r','--','underneath')]:
    s_=out[sg]; zz=s_.y[0]+1j*s_.y[1]; zz=zz+a**2/zz; ax[1].plot(zz.real+0.5,zz.imag,color=cl,ls=ls,label=lab)
ax[1].plot([0,1],[0,0],'b-',lw=2); ax[1].set_xlabel('$x/c$'); ax[1].set_ylabel('$y/c$'); ax[1].set_xlim(-1.5,2.5); ax[1].set_ylim(-0.3,0.3); ax[1].legend(fontsize=8,loc='upper left'); fig.tight_layout(); fs.save(fig,'ch25_more6_lift',params=dict(alpha_deg=5))
