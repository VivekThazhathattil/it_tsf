"""ch24 round 6: hydraulic jump, metacentric stability, draining with unsteady Bernoulli, normal shock, slip Poiseuille, Ekman layer in a teacup."""
import numpy as np, figstyle as fs
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve
plt = fs.plt
def pm(s): print(s, flush=True)
g=9.81
# ---- A hydraulic jump
pm('--- A jump'); h1=0.2; u1=6.0; q=h1*u1; Fr1=u1/np.sqrt(g*h1); h2=0.5*h1*(np.sqrt(1+8*Fr1**2)-1); u2=q/h2; Fr2=u2/np.sqrt(g*h2)
S=lambda h: q**2/(g*h)+0.5*h**2  # specific force /(rho g)... per rho g: q^2/(g h)+h^2/2
E=lambda h: h+q**2/(2*g*h**2)
pm('q=%.3f Fr1=%.3f h2=%.4f u2=%.4f Fr2=%.4f'%(q,Fr1,h2,u2,Fr2)); pm('momentum check S1=%.5f S2=%.5f'%(S(h1),S(h2)))
dE=E(h1)-E(h2); pm('head loss %.4f m, formula (h2-h1)^3/(4 h1 h2)=%.4f, power per m width %.2f kW (rho=1000), fraction of upstream head %.3f'%(dE,(h2-h1)**3/(4*h1*h2),1000*g*q*dE/1e3,dE/E(h1)))
# energy-conserving alternate depth
ha=brentq(lambda h:E(h)-E(h1),np.sqrt(q**2/g)**(2/3)+1e-6,10); pm('energy-conserving alternate depth %.4f m (momentum would be violated: S=%.5f vs %.5f)'%(ha,S(ha),S(h1)))
hh=np.linspace(0.08,2.2,500); hc=(q**2/g)**(1/3); pm('critical depth %.4f'%hc)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(S(hh),hh,'k-',label='specific force $q^2/(gh)+h^2/2$'); ax[0].plot(E(hh)**1,hh,'r--',label='specific energy $E$ (m)') if False else None
ax[0].plot(hh*0+S(h1),hh,'b:',lw=0.8); ax[0].plot([S(h1)],[h1],'ko'); ax[0].plot([S(h2)],[h2],'ks'); ax[0].set_xlabel('specific force $S$ (m$^2$)'); ax[0].set_ylabel('depth $h$ (m)'); ax[0].set_xlim(0,1.8); ax[0].set_ylim(0,2.2); ax[0].annotate('upstream',(S(h1),h1),(0.2,0.3),fontsize=8,arrowprops=dict(arrowstyle='-',lw=0.5)); ax[0].annotate('conjugate depth',(S(h2),h2),(0.95,1.25),fontsize=8,arrowprops=dict(arrowstyle='-',lw=0.5))
ax[1].plot(E(hh),hh,'k-'); ax[1].plot([E(h1)]*2,[h1,ha],'r--'); ax[1].plot([E(h1)],[h1],'ko'); ax[1].plot([E(h1)],[ha],'r^',label='same energy (not a jump)'); ax[1].plot([E(h2)],[h2],'ks',label='after the jump'); ax[1].axhline(hc,color='c',ls=':',label='critical depth'); ax[1].set_xlabel('specific energy $E=h+q^2/(2gh^2)$ (m)'); ax[1].set_ylabel('depth $h$ (m)'); ax[1].set_xlim(0,5); ax[1].set_ylim(0,2.2); ax[1].legend(fontsize=7,loc='upper right')
fig.tight_layout(); fs.save(fig,'ch24_more6_jump',params=dict(h1=h1,u1=u1))
# ---- B metacentre
pm('--- B metacentre')
def clip(poly,n,c):  # keep points with n.x <= c
    out=[]
    for i in range(len(poly)):
        P=poly[i]; Q=poly[(i+1)%len(poly)]; dp=n@P-c; dq=n@Q-c
        if dp<=0: out.append(P)
        if dp*dq<0: out.append(P+(Q-P)*dp/(dp-dq))
    return np.array(out)
def area_cen(p):
    x,y=p[:,0],p[:,1]; x1,y1=np.roll(x,-1),np.roll(y,-1); cr=x*y1-x1*y; A=cr.sum()/2
    return A,np.array([((x+x1)*cr).sum(),((y+y1)*cr).sum()])/(6*A)
Bw,D,d0=10.0,6.0,2.0
def GZ(phi,KG):
    # body coords (y athwartships, z up from keel); earth frame by rotating through phi
    c,s=np.cos(phi),np.sin(phi); R=np.array([[c,-s],[s,c]])
    body=np.array([[-Bw/2,0],[Bw/2,0],[Bw/2,D],[-Bw/2,D]])
    pe=body@R.T
    w=brentq(lambda w: (area_cen(clip(pe,np.array([0,1.]),w))[0] if (w>pe[:,1].min()) else 0)-Bw*d0,pe[:,1].min()+1e-9,pe[:,1].max()-1e-9)
    A,cb=area_cen(clip(pe,np.array([0,1.]),w)); G=R@np.array([0,KG]); return -(cb[0]-G[0])
BM=Bw**2/(12*d0); KB=d0/2
res={}
for KG in [3.0,4.5,5.3]:
    GM=KB+BM-KG; ph=np.radians(np.linspace(0.01,50,200)); gz=np.array([GZ(p,KG) for p in ph]); res[KG]=(GM,ph,gz)
    pm('KG=%.1f GM=%.3f: GZ(5deg)=%.4f vs GM sin5=%.4f ; wall-sided %.4f'%(KG,GM,GZ(np.radians(5),KG),GM*np.sin(np.radians(5)),np.sin(np.radians(5))*(GM+0.5*BM*np.tan(np.radians(5))**2)))
GM=res[5.3][0]; loll=np.degrees(np.arctan(np.sqrt(-2*GM/BM))); ph,gz=res[5.3][1:]; zc=np.degrees(ph[np.where(np.diff(np.sign(gz))!=0)[0]]); pm('KG=5.3: GM=%.3f, loll angle wall-sided %.2f deg; numeric zero crossings %s'%(GM,loll,np.round(zc,2)))
pm('BM=%.4f KB=%.1f; max GM before KG>KB+BM: KGmax=%.3f'%(BM,KB,KB+BM))
fig,ax=plt.subplots(figsize=(5.2,3.3))
for (KG,(GM,ph,gz)),ls,c in zip(res.items(),['-','--','-.'],['k','r','b']): ax.plot(np.degrees(ph),gz,color=c,ls=ls,label='$KG=%.1f$ m, $GM=%.2f$ m'%(KG,GM))
ax.axhline(0,color='k',lw=0.5); ax.set_xlabel('heel angle $\\varphi$ (deg)'); ax.set_ylabel('righting arm $GZ$ (m)'); ax.legend(fontsize=8,loc='upper left'); ax.set_ylim(-0.6,2.0); ax.axvline(21.8,color='g',ls=':',lw=0.8); fig.tight_layout(); fs.save(fig,'ch24_more6_gm',params=dict(B=Bw,D=D,d=d0))
# ---- C draining
pm('--- C draining'); 
def drain(AT_A,L,K,h0,inertia=True,tmax=None):
    def f(t,y):
        h,v=y
        dv=(g*h-(1+K)*v**2/2)/L if inertia else 0
        return [-v/AT_A,dv]
    if not inertia:
        v0=np.sqrt(2*g*h0/(1+K))
        def f2(t,y): return [-np.sqrt(2*g*max(y[0],0)/(1+K))/AT_A,0]
        ev=lambda t,y:y[0]-1e-4; ev.terminal=True
        return solve_ivp(f2,[0,tmax],[h0,v0],events=ev,max_step=tmax/4000,rtol=1e-8)
    ev=lambda t,y:y[0]-1e-4; ev.terminal=True
    return solve_ivp(f,[0,tmax],[h0,0.0],events=ev,max_step=tmax/4000,rtol=1e-8)
for name,(r_,L,K,h0,tm) in {'big tank, 2 m pipe':(1592.,2.0,0.5,1.0,2000.),'tank only 5x pipe area, 5 m pipe':(5.,5.0,0.5,1.0,60.)}.items():
    a=drain(r_,L,K,h0,True,tm); b=drain(r_,L,K,h0,False,tm); pm('%s: drain time with inertia %.3f s, quasi-steady %.3f s, analytic quasi %.3f s'%(name,a.t_events[0][0],b.t_events[0][0],(r_/1)*np.sqrt(2*h0*(1+K)/g)*(1-1e-2**0.5*0)))
a=drain(5.,5.0,0.5,1.0,True,60); b=drain(5.,5.0,0.5,1.0,False,60)
pm('case 2 max speed with inertia %.3f m/s, quasi-steady initial %.3f m/s; first 1 s: v(0.5)=%.3f v(1)=%.3f'%(a.y[1].max(),np.sqrt(2*g/1.5),np.interp(0.5,a.t,a.y[1]),np.interp(1,a.t,a.y[1])))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
t=np.linspace(0,2.9,300); ya=np.interp(t,a.t,a.y[0]); yb=np.interp(t,b.t,b.y[0]); ax[0].plot(t,ya,'k-',label='unsteady Bernoulli'); ax[0].plot(t,yb,'r--',label='quasi-steady (Torricelli)'); ax[0].set_xlabel('time $t$ (s)'); ax[0].set_ylabel('water depth $h$ (m)'); ax[0].legend(fontsize=8)
va=np.interp(t,a.t,a.y[1]); ax[1].plot(t,va,'k-',label='unsteady Bernoulli'); ax[1].plot(t,np.sqrt(2*g*yb/1.5),'r--',label='quasi-steady'); ax[1].set_xlabel('time $t$ (s)'); ax[1].set_ylabel('pipe speed $v$ (m/s)'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch24_more6_drain',params=dict(AT_A=5,L=5,K=0.5))
# ---- D shock
pm('--- D shock'); gam=1.4
def shock(M1):
    p=1+2*gam/(gam+1)*(M1**2-1); r=(gam+1)*M1**2/((gam-1)*M1**2+2); T=p/r; M2=np.sqrt(((gam-1)*M1**2+2)/(2*gam*M1**2-(gam-1))); ds=gam/(gam-1)*np.log(T)-np.log(p)
    p0=((1+(gam-1)/2*M2**2)/(1+(gam-1)/2*M1**2))**(gam/(gam-1))*p
    return p,r,T,M2,ds,p0
for M in [2.0,3.0,0.5]:
    p,r,T,M2,ds,p0=shock(M); pm('M1=%.1f p2/p1 %.4f rho2/rho1 %.4f T2/T1 %.4f M2 %.4f ds/R %.4f p02/p01 %.4f'%(M,p,r,T,M2,ds,p0))
# verify by solving conservation laws numerically for M1=2
R_=287.; T1=250.; p1=50e3; rho1=p1/(R_*T1); c1=np.sqrt(gam*R_*T1); u1=2*c1; cp=gam*R_/(gam-1)
def F(z):
    rho2,u2,T2=z; p2=rho2*R_*T2
    return [rho1*u1-rho2*u2,(p1+rho1*u1**2)-(p2+rho2*u2**2),(cp*T1+u1**2/2)-(cp*T2+u2**2/2)]
rho2,u2,T2=fsolve(F,[2.5*rho1,0.4*u1,1.6*T1],xtol=1e-12); p2=rho2*R_*T2; pm('solved: rho1 %.4f u1 %.2f c1 %.2f | rho2/rho1 %.4f u2 %.2f T2 %.2f K p2 %.1f kPa p2/p1 %.4f'%(rho1,u1,c1,rho2/rho1,u2,T2,p2/1e3,p2/p1))
Ms=np.linspace(0.3,4,400); out=np.array([shock(M) for M in Ms])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); ok=Ms>=1
ax[0].plot(Ms[ok],out[ok,0],'k-',label='$p_2/p_1$'); ax[0].plot(Ms[ok],out[ok,1],'r--',label='$\\rho_2/\\rho_1$'); ax[0].plot(Ms[ok],out[ok,2],'b-.',label='$T_2/T_1$'); ax[0].plot(Ms[ok],out[ok,3]*5,'g:',label='$5M_2$'); ax[0].set_xlabel('upstream Mach number $M_1$'); ax[0].set_ylabel('ratio across the shock'); ax[0].legend(fontsize=8)
ax[1].plot(Ms[ok],out[ok,4],'k-',label='compression shock'); ax[1].plot(Ms[~ok],out[~ok,4],'r--',label='"expansion shock" (forbidden)'); ax[1].axhline(0,color='k',lw=0.5); ax[1].set_xlabel('upstream Mach number $M_1$'); ax[1].set_ylabel('entropy jump $\\Delta s/R$'); ax[1].legend(fontsize=8,loc='upper left'); fig.tight_layout(); fs.save(fig,'ch24_more6_shock',params=dict(gamma=gam))
# ---- E slip Poiseuille
pm('--- E slip'); kB=1.380649e-23; dmol=3.7e-10; lam=kB*293/(np.sqrt(2)*np.pi*dmol**2*101325); pm('air mean free path (hard sphere, d=3.7e-10 m, 293 K, 1 atm): %.3g m'%lam)
r=np.linspace(0,1,2001)
for ls_ in [0,0.05,0.1,0.5,2]:
    u=(1-r**2+2*ls_); Q=np.trapezoid(u*2*np.pi*r,r); pm('ls/R=%.2f: Q/Q0=%.4f formula %.4f ; wall speed/centre %.4f ; mean/max %.4f'%(ls_,Q/(np.pi/2),1+4*ls_,2*ls_/(1+2*ls_),Q/np.pi/(1+2*ls_)))
for R_um,ls in [(10e-6,lam),(1e-6,lam),(1e-6,50e-9),(100e-9,50e-9)]: pm('R=%.2g m, slip length %.3g m: enhancement 1+4 ls/R=%.4f; Kn=lam/(2R)=%.4f'%(R_um,ls,1+4*ls/R_um,lam/(2*R_um)))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
for ls_,c,st in [(0,'k','-'),(0.1,'r','--'),(0.5,'b','-.'),(2,'g',':')]: ax[0].plot((1-r**2+2*ls_)/(1+2*ls_),r,color=c,ls=st,label='$\\ell_s/R=%g$'%ls_)
ax[0].set_xlabel('$u/u_{\\max}$'); ax[0].set_ylabel('radius $r/R$'); ax[0].legend(fontsize=8,loc='lower left'); ax[0].set_xlim(0,1.05)
x=np.linspace(0,3,100); ax[1].plot(x,1+4*x,'k-',label='pipe $1+4\\ell_s/R$'); ax[1].plot(x,1+6*x,'r--',label='channel $1+6\\ell_s/h$'); ax[1].set_xlabel('slip length over radius (pipe) or gap (channel)'); ax[1].set_ylabel('flow-rate enhancement $Q/Q_0$'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch24_more6_slip')
# ---- F Ekman
pm('--- F Ekman'); nu=1e-6; Om=5.0; H=0.06; V=Om*0.02; dE=np.sqrt(nu/Om); z=np.linspace(0,8*dE,2000); s=z/dE
ur=-V*np.exp(-s)*np.sin(s); ut=V*(1-np.exp(-s)*np.cos(s))  # azimuthal speed in the lab frame: fluid frame velocity w=-iV e^{-(1+i)s}: u_theta_rel=-V e^{-s} cos s, lab = V + that
pm('delta_E=%.4f mm; max inward speed %.4f m/s at z=%.4f mm (analytic %.4f V at s=pi/4: %.4f)'%(dE*1e3,-ur.min(),z[np.argmin(ur)]*1e3,np.exp(-np.pi/4)*np.sin(np.pi/4),np.exp(-np.pi/4)*np.sin(np.pi/4)*V))
pm('transport numeric %.6g analytic V delta/2 %.6g'%(np.trapezoid(-ur,z),V*dE/2))
# FD check of BVP 2 Om i w = nu w'' , w(0)=-iV, w(inf)=0
from scipy.sparse import diags; from scipy.sparse.linalg import spsolve
n=4000; zz=np.linspace(0,20*dE,n+1); h=zz[1]-zz[0]; Aa=diags([np.ones(n-2),-2*np.ones(n-1)-2j*Om*h**2/nu*np.ones(n-1)*1,np.ones(n-2)],[-1,0,1],format='csc')
# interior unknowns w1..w_{n-1}; w0=-iV, w_n=0 ; (w_{j-1}-2w_j+w_{j+1}) = (2 i Om h^2/nu) w_j
Aa=diags([np.ones(n-2),-2*np.ones(n-1)-2j*Om*h**2/nu,np.ones(n-2)],[-1,0,1],format='csc'); rhs=np.zeros(n-1,dtype=complex); rhs[0]=-(-1j*V)
w=np.r_[-1j*V,spsolve(Aa,rhs),0]; pm('FD check max |Re w - u_r| = %.2e m/s'%np.max(np.abs(w.real-np.interp(zz,z,ur,right=0))))
pm('spin-up/down time ~ H/sqrt(nu Om)=%.1f s; viscous diffusion time H^2/nu=%.0f s; Ekman number nu/(Om H^2)=%.2e'%(H/np.sqrt(nu*Om),H**2/nu,nu/(Om*H**2)))
pm('bulk pressure gradient dp/dr = rho Om^2 r at r=2cm: %.2f Pa/m; Ekman-layer volume flux per metre of circumference at r=2 cm: %.3g m2/s'%(1000*Om**2*0.02,V*dE/2))
fig,ax=plt.subplots(figsize=(5.2,3.3)); ax[0].remove() if False else None
ax.plot(ur/V,z*1e3,'k-',label='radial $u_r/V$ (inward)'); ax.plot((ut-V)/V,z*1e3,'r--',label='azimuthal deficit $(u_\\theta-V)/V$'); ax.axvline(0,color='k',lw=0.4); ax.set_xlabel('velocity relative to the interior, over $V$'); ax.set_ylabel('height above the bottom $z$ (mm)'); ax.legend(fontsize=8,loc='upper right'); fig.tight_layout(); fs.save(fig,'ch24_more6_ekman',params=dict(nu=nu,Omega=Om))
