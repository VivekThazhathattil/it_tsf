"""Round-6 figures for ch31: Elder river dispersion, numerical diffusion of advection schemes, filling box, room CO2, eddy diffusivity vs Taylor, Reynolds analogy numbers."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, sys
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
def fig_elder():
    kap=0.4
    # u' = (u*/kap)(ln z + 1), eps = kap u* z (1-z), h=u*=1 ; K = -int u' G dz, G(z)=int_0^z F/eps, F=int_0^z u' = (z ln z)/kap
    Gi=lambda z: quad(lambda s: np.log(s)/(1-s),0,z,limit=200)[0]/kap**2
    zs=np.concatenate([np.geomspace(1e-6,0.5,200),np.linspace(0.5,1-1e-9,200)[1:]]); G=np.array([Gi(z) for z in zs]); up=(np.log(zs)+1)/kap
    integ=(zs*np.log(zs)/kap)**2/(kap*zs*(1-zs)); Kc=np.concatenate([[0],np.cumsum(0.5*(integ[1:]+integ[:-1])*np.diff(zs))])
    K=quad(lambda z:-(np.log(z)+1)/kap*Gi(z),0,1,limit=200)[0]; print('Elder-Taylor integral for kappa=0.40: K/(h u*) = %.4f (quad)'%K)
    # independent route: finite-volume solution of the cell problem (eps b')' = -u', b'(0)=b'(1)=0 flux; K = -int u' b dz with int b..: use K = int eps (b')^2 dz
    n=4000; zf=np.linspace(0,1,n+1); zc=0.5*(zf[1:]+zf[:-1]); dz=1./n
    # eps b' = -F(z) with F=int_0^z u'; so b' = -F/eps ; K = int eps b'^2 dz = int F^2/eps dz
    Kb=quad(lambda z:(z*np.log(z)/kap)**2/(kap*z*(1-z)),0,1,limit=200)[0]; print('second route K = int F^2/eps dz = %.4f'%Kb)
    for k in (0.38,0.40,0.41): Kk=quad(lambda z:(z*np.log(z)/k)**2/(k*z*(1-z)),0,1,limit=200)[0]; print('kappa=%.2f: K/(h u*)=%.3f'%(k,Kk))
    h=2.;us=0.1; print('river h=%.1f m, u*=%.2f m/s: K=%.3f m2/s ; time to mix over depth h^2/(eps_mean)=%.1f s where eps_mean=kappa u* h/6=%.4f'%(h,us,Kb*h*us,h**2/(kap*us*h/6),kap*us*h/6))
    W=50.;U=1.0; print('Fischer-type estimate 0.011 U^2 W^2/(h u*) = %.0f m2/s  (ratio to Elder: %.0f)'%(0.011*U**2*W**2/(h*us),0.011*U**2*W**2/(h*us)/(Kb*h*us)))
    L=10000.; Kf=0.011*U**2*W**2/(h*us); print('spread over L=10 km (t=%.0f s): sigma_x = sqrt(2Kt) = %.0f m (Fischer) vs %.0f m (Elder)'%(L/U,np.sqrt(2*Kf*L/U),np.sqrt(2*Kb*h*us*L/U)))
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); ax[0].plot(up,zs,'k-',label=r"$u'/u_*$"); ax[0].plot(kap*zs*(1-zs)*10,zs,'r--',label=r'$10\,\varepsilon_z/(u_*h)$'); ax[0].axvline(0,color='grey',ls=':'); ax[0].set_xlim(-8,3); ax[0].set_xlabel('velocity deviation / eddy diffusivity'); ax[0].set_ylabel(r'height $z/h$'); ax[0].legend(fontsize=8,loc='lower right')
    ax[1].semilogx(zs,Kc/Kc[-1],'k-'); ax[1].set_xlabel(r'height $z/h$'); ax[1].set_ylabel(r'cumulative share of $K$ below $z$'); ax[1].set_ylim(0,1.05); ax[1].set_xlim(1e-3,1)
    ax[0].text(.05,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.05,.9,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch31_more6_elder',params=dict(kappa=kap))
    zz=0.1; print('share of K from z<0.1h: %.2f ; from z<0.01h: %.2f'%(np.interp(0.1,zs,Kc)/Kc[-1],np.interp(0.01,zs,Kc)/Kc[-1]))
def fig_numdiff():
    N=200; dx=1./N; x=(np.arange(N)+.5)*dx; u=1.; cfl=0.5; dt=cfl*dx/u; T=1.0; nst=int(round(T/dt)); s0=0.05
    g0=np.exp(-0.5*((x-0.5)/s0)**2); th0=np.where(abs(x-0.5)<0.15,1.,0.)
    def adv(q0,scheme):
        q=q0.copy()
        for _ in range(nst):
            if scheme=='upwind': q=q-cfl*(q-np.roll(q,1))
            elif scheme=='LW': q=q-0.5*cfl*(np.roll(q,-1)-np.roll(q,1))+0.5*cfl**2*(np.roll(q,-1)-2*q+np.roll(q,1))
            elif scheme=='minmod':
                def flux(q):
                    dl=q-np.roll(q,1); dr=np.roll(q,-1)-q; sl=np.where(dl*dr>0,np.sign(dl)*np.minimum(abs(dl),abs(dr)),0.); qf=q+0.5*(1-cfl)*sl; return qf  # face value at i+1/2 (Lax-Wendroff-type limited)
                qf=flux(q); q=q-cfl*(qf-np.roll(qf,1))
            elif scheme=='central4RK4':
                f=lambda q:-(8*(np.roll(q,-1)-np.roll(q,1))-(np.roll(q,-2)-np.roll(q,2)))/(12*dx)*u
                k1=f(q);k2=f(q+.5*dt*k1);k3=f(q+.5*dt*k2);k4=f(q+dt*k3); q=q+dt/6*(k1+2*k2+2*k3+k4)
        return q
    res={}; names={'upwind':'first-order upwind','LW':'Lax--Wendroff','minmod':'minmod-limited (TVD)','central4RK4':'4th-order central + RK4'}
    print('one revolution, N=%d cells, CFL=%.1f, Gaussian sigma=%.3f (=%.1f cells), top hat width 0.3'%(N,cfl,s0,s0/dx))
    for sc in names:
        qg=adv(g0,sc); qt=adv(th0,sc); e2=np.sqrt(np.mean((qg-g0)**2))/np.sqrt(np.mean(g0**2)); var=np.sum(qg*(x-0.5)**2)/np.sum(qg) if True else 0
        mg=np.sum(qg*x)/np.sum(qg); varg=np.sum(qg*(x-mg)**2)/np.sum(qg)
        res[sc]=(qg,qt); print('%-26s: Gaussian rel. L2 error %.4f, peak %.3f (exact 1), variance growth %.2e (2 D_num T = %.2e for upwind) ; top hat: max %.3f min %.3f, total variation %.2f (exact 2)'%(names[sc],e2,qg.max(),varg-s0**2,2*0.5*u*dx*(1-cfl)*T if sc=='upwind' else float('nan'),qt.max(),qt.min(),np.sum(abs(np.roll(qt,-1)-qt))))
    print('D_num upwind = u dx (1-CFL)/2 = %.2e ; for water scalar D=1.5e-9 m2/s, u=0.1 m/s, dx=1 mm: u dx/2=%.1e m2/s ratio %.1e'%(u*dx*(1-cfl)/2,0.1*1e-3/2,0.1*1e-3/2/1.5e-9))
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); sty={'upwind':('r','--'),'LW':('b','-.'),'minmod':('c',':'),'central4RK4':('m',(0,(5,1,1,1,1,1)))}
    ax[0].plot(x,g0,'k-',label='exact'); ax[1].plot(x,th0,'k-',label='exact')
    for sc,(c,l) in sty.items(): ax[0].plot(x,res[sc][0],color=c,ls=l,label=names[sc]); ax[1].plot(x,res[sc][1],color=c,ls=l,label=names[sc])
    for a,t in zip(ax,('(a)','(b)')): a.set_xlabel(r'position $x$'); a.set_ylabel(r'scalar $\theta$'); a.text(.88 if t=='(a)' else .03,.9,t,transform=a.transAxes)
    ax[0].set_xlim(0.2,0.8); ax[1].set_xlim(0.2,0.8); ax[1].set_ylim(-0.3,1.4); ax[0].legend(fontsize=7,loc='upper left'); fig.tight_layout(); fs.save(fig,'ch31_more6_numdiff',params=dict(N=N,cfl=cfl,T=T))
def mtt_const(alpha=0.1):
    # integrate top-hat MTT in uniform ambient from near the source (pure plume): Q = pi b^2 w, M=pi b^2 w^2, F=pi b^2 w g'
    F=1.; z0=1e-3; # start from a pure-plume-like initial state on the exact similarity: use virtual-origin solution via long integration starting with arbitrary small source
    def rhs(z,y): Q,M=y; w=M/Q; b=np.sqrt(Q/(np.pi*w)); return [2*alpha*np.sqrt(np.pi)*np.sqrt(M),F*Q/M]
    sol=solve_ivp(rhs,[0,10],[1e-3,1e-3],rtol=1e-10,dense_output=True); z=np.linspace(2,10,5); Qn=sol.sol(z)[0]
    # fit Q = C F^(1/3) (z+z0)^(5/3): estimate C from local slope
    Qz=sol.sol(8.)[0]; zv=8+0*0; 
    return sol
def fig_fill():
    alpha=0.1; C=(6*alpha/5)*(9*alpha/10)**(1/3)*np.pi**(2/3)
    # verify with MTT integration: Q^(3/5) must be linear in z with slope (3/5) C^(3/5) F^(1/5)
    F=1.; rhs=lambda z,y:[2*alpha*np.sqrt(np.pi)*np.sqrt(y[1]),F*y[0]/y[1]]
    sol=solve_ivp(rhs,[0,20],[1e-4,1e-4],rtol=1e-11,atol=1e-14,dense_output=True); zz=np.array([5.,10.,15.,20.]); Qs=sol.sol(zz)[0]; slope=np.polyfit(zz,Qs**0.6,1)[0]; Cn=slope**(5/3)/F**(1/3)
    print('plume constant: C(formula)=%.4f ; C from numerical MTT integration (slope of Q^(3/5)) = %.4f'%(C,Cn))
    A=25.;H=3.; P=100.; F0=9.81/293.15*P/(1.2*1005.); print('room %.0f m2 x %.0f m, heater %.0f W: F=%.3e m4/s3'%(A,H,P,F0))
    # front: A dz/dt = -C F^(1/3) z^(5/3)  -> z^(-2/3)=H^(-2/3)+(2C/3A)F^(1/3) t
    zf=lambda t:(H**(-2/3)+(2*C/(3*A))*F0**(1/3)*t)**(-1.5); 
    tz=lambda z:((z**(-2/3)-H**(-2/3))*3*A/(2*C*F0**(1/3)))
    sol2=solve_ivp(lambda t,z:[-C*F0**(1/3)*z[0]**(5/3)/A],[0,2000],[H],rtol=1e-10,dense_output=True); print('numerical ODE vs closed form at t=300,600,1200 s: %s vs %s'%(np.round(sol2.sol([300,600,1200])[0],4),np.round(zf(np.array([300,600,1200.])),4)))
    for z in (2.5,2.0,1.5,1.0): print('front reaches z=%.1f m after %.0f s (%.1f min); plume volume flux there %.4f m3/s = %.1f m3/h (room volume %.0f m3, air change %.2f /h)'%(z,tz(z),tz(z)/60,C*F0**(1/3)*z**(5/3),3600*C*F0**(1/3)*z**(5/3),A*H,3600*C*F0**(1/3)*z**(5/3)/(A*H)))
    t=np.linspace(0,3600,300); fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.plot(t/60,zf(t),'k-',label=r'front height, $P=100$ W'); 
    for P2,c,l in ((300,'r','--'),(1000,'b','-.')):
        F2=9.81/293.15*P2/(1.2*1005.); z2=lambda t:(H**(-2/3)+(2*C/(3*A))*F2**(1/3)*t)**(-1.5); ax.plot(t/60,z2(t),color=c,ls=l,label=r'$P=%d$ W'%P2); print('P=%d W: front at 2 m after %.1f min'%(P2,((2**(-2/3)-H**(-2/3))*3*A/(2*C*F2**(1/3)))/60))
    ax.set_xlabel('time (min)'); ax.set_ylabel(r'front height $z_f$ (m)'); ax.legend(fontsize=8,loc='upper right'); fig.tight_layout(); fs.save(fig,'ch31_more6_fill',params=dict(alpha=alpha,A=A,H=H))
def fig_room():
    V=9*7*3.; n=25; G=n*0.0052e-3; Cout=420e-6; print('room V=%.0f m3, %d people, CO2 generation %.3e m3/s'%(V,n,G))
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); t=np.linspace(0,3*3600,500)
    for ach,c,l in ((0.5,'k','-'),(1,'r','--'),(3,'b','-.'),(6,'c',':')):
        lam=ach/3600.; Cs=Cout+G/(lam*V); C=Cs+(Cout-Cs)*np.exp(-lam*t); ax[0].plot(t/60,C*1e6,color=c,ls=l,label='%.1f ACH'%ach)
        t1000=-np.log((1000e-6-Cs)/(Cout-Cs))/lam if Cs>1000e-6 else np.inf; print('ACH=%.1f: steady CO2 = %.0f ppm; time to 1000 ppm = %s ; time constant 1/lambda = %.0f min ; ventilation per person %.1f L/s'%(ach,Cs*1e6,'%.0f min'%(t1000/60) if np.isfinite(t1000) else 'never',1/lam/60,ach*V/3600*1000/n))
    ax[0].axhline(1000,color='grey',ls=':'); ax[0].set_xlabel('time after occupancy starts (min)'); ax[0].set_ylabel(r'CO$_2$ (ppm)'); ax[0].legend(fontsize=8,loc='upper left')
    # two-zone: breathing zone (volume V1=0.3V) with source, rest V2; exchange flow q between them; fresh air Q enters zone 2? -> supply into zone 2, extract from zone1? simple: supply to zone 2, exhaust from zone 2, exchange q
    Q=3*V/3600.; V1=0.3*V; V2=0.7*V
    def two(q):
        f=lambda t,y:[(G+q*(y[1]-y[0]))/V1,(q*(y[0]-y[1])+Q*(Cout-y[1]))/V2]
        s=solve_ivp(f,[0,3*3600],[Cout,Cout],t_eval=t,rtol=1e-9); return s.y
    lam=Q/V; Cs=Cout+G/(lam*V); Cm=Cs+(Cout-Cs)*np.exp(-lam*t); ax[1].plot(t/60,Cm*1e6,'k-',label='well mixed')
    for q,c,l in ((5*Q,'r','--'),(1*Q,'b','-.'),(0.25*Q,'c',':')):
        y=two(q); ax[1].plot(t/60,y[0]*1e6,color=c,ls=l,label=r'breathing zone, $q=%.2g\,Q$'%(q/Q)); print('exchange q=%.2f Q (turnover %.0f s): breathing-zone steady CO2 = %.0f ppm (well-mixed %.0f)'%(q/Q,V1/q,(Cout+G/Q+G/q)*1e6 ,Cs*1e6))
    ax[1].axhline(1000,color='grey',ls=':'); ax[1].set_xlabel('time after occupancy starts (min)'); ax[1].set_ylabel(r'CO$_2$ (ppm)'); ax[1].legend(fontsize=7,loc='center right',bbox_to_anchor=(1,0.58)); ax[1].set_ylim(0,4900)
    ax[0].text(.6,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.05,.9,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch31_more6_room',params=dict(V=V,n=n))
    u=0.1;L=3.; print('mixing time of the air by turbulence/jets: L/u = %.0f s vs ventilation time 1/lambda=%.0f s (3 ACH): ratio %.3f'%(L/u,V/Q,L/u/(V/Q)))
def fig_eddy():
    sw=0.5;TL=100.; K=sw**2*TL; t=np.logspace(-0.5,3.5,200); s2=2*sw**2*TL**2*(t/TL-1+np.exp(-t/TL)); bal=(sw*t)**2; dif=2*K*t
    print('sigma_w=%.1f m/s, T_L=%.0f s: K=%.1f m2/s ; at t=10 s: Taylor %.1f m2, diffusion 2Kt=%.0f m2 (x%.1f), ballistic %.1f m2 ; at t=1000 s: Taylor %.3e diffusion %.3e (ratio %.3f)'%(sw,TL,K,np.interp(10,t,s2),2*K*10,2*K*10/np.interp(10,t,s2),(sw*10)**2,np.interp(1000,t,s2),2*K*1000,np.interp(1000,t,s2)/(2*K*1000)))
    print('time for diffusion to be within 10%% of Taylor: t such that 1-TL/t(1-exp(-t/TL))... -> '+str(t[np.argmax(s2/dif>0.9)]))
    fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.loglog(t,s2,'k-',label="Taylor's exact result"); ax.loglog(t,dif,'r--',label=r'gradient diffusion $2Kt$'); ax.loglog(t,bal,'b-.',label=r'ballistic $(\sigma_wt)^2$'); ax.axvline(TL,color='grey',ls=':'); ax.set_xlabel(r'time $t$ (s)'); ax.set_ylabel(r'$\sigma^2$ (m$^2$)'); ax.legend(fontsize=8,loc='upper left'); fig.tight_layout(); fs.save(fig,'ch31_more6_eddy',params=dict(sigma_w=sw,TL=TL))
    # eddy diffusivity numbers
    for nm,val in (('surface layer z=10 m u*=0.3 m/s: kappa u* z',0.4*0.3*10),('ocean mixed layer z=10 m u*=0.01: kappa u* z',0.4*0.01*10),('ocean interior Gamma eps/N^2, eps=1e-9, N=5e-3, Gamma=0.2',0.2*1e-9/25e-6)): print('%-60s K=%.2e m2/s ; ratio to D_air 2e-5: %.1e ; to D_heat water 1.4e-7: %.1e'%(nm,val,val/2e-5,val/1.4e-7))
def fig_analogy():
    from scipy.interpolate import interp1d
    kap=0.41; B=5.0
    def U_sp(yp):
        f=lambda u: u+np.exp(-kap*B)*(np.exp(kap*u)-1-kap*u-(kap*u)**2/2-(kap*u)**3/6)-yp
        return brentq(f,0,70)
    yp=np.geomspace(1e-3,1e3*1.0,3000); Up=np.array([U_sp(y) for y in yp]); dUdy=np.gradient(Up,yp); nut=1/dUdy-1
    print('delta+ = 1000: U_e+ = %.2f ; Cf=%.5f'%(Up[-1],2/Up[-1]**2))
    for Pr in (0.71,7.0):
        for Prt in (0.85,1.0):
            dT=1/(1/Pr+nut/Prt); Th=np.trapezoid(dT,yp); St=1/(Up[-1]*Th); print('Pr=%.2f Pr_t=%.2f: Theta_e+=%.2f ; St=%.5f ; St/(Cf/2)=%.3f ; Chilton-Colburn Pr^(-2/3)=%.3f'%(Pr,Prt,Th,St,St/(1/Up[-1]**2),Pr**(-2/3)))
    print('sublayer: Theta+ = Pr y+ for y+<~3; at y+=5 U+=%.2f'%U_sp(5.))
if __name__=='__main__':
    for a in sys.argv[1:]: {'elder':fig_elder,'numdiff':fig_numdiff,'fill':fig_fill,'room':fig_room,'eddy':fig_eddy,'analogy':fig_analogy}[a]()
