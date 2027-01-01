"""Round-6 figures for ch30: ship-hull roughness, Cf(Re_theta) from log-law+wake vs power law, Orr-Sommerfeld critical Reynolds number, log-law overlap."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, sys, scipy.linalg as sl
from scipy.integrate import quad
from scipy.optimize import brentq
def fig_hull():
    cfs=lambda Re: 0.455/np.log10(Re)**2.58; cfr=lambda L,ks: (1.89+1.62*np.log10(L/ks))**-2.5; loc=lambda x,ks:(2.87+1.58*np.log10(x/ks))**-2.5
    L=300.; ks=150e-6; chk=quad(lambda x:loc(x,ks),1e-3,L,limit=200)[0]/L
    # local formula integral (from x0 small) vs mean formula
    print('check: mean of local rough formula over 0<x<L (ks=150um): %.5f vs mean formula %.5f (diff %.1f%%)'%(chk,cfr(L,ks),100*(chk/cfr(L,ks)-1)))
    U=12.; nu=1.2e-6; rho=1025.; S=13000.; Re=U*L/nu; print('Re_L=%.2e ; smooth Cf=%.5f'%(Re,cfs(Re)))
    for ks in (30e-6,150e-6,300e-6):
        c=cfr(L,ks); ut=U*np.sqrt(max(c,cfs(Re))/2); print('ks=%3.0f um: fully rough Cf=%.5f (ratio to smooth %.2f); ks+ = %.0f ; drag at U=12: smooth %.2f MN rough-limit %.2f MN ; power %.1f MW vs %.1f MW'%(ks*1e6,c,c/cfs(Re),ks*ut/nu,0.5*rho*U**2*S*cfs(Re)/1e6,0.5*rho*U**2*S*c/1e6,0.5*rho*U**3*S*cfs(Re)/1e6,0.5*rho*U**3*S*c/1e6))
    Ls=np.logspace(0,3,100); fig,ax=plt.subplots(figsize=(5.2,3.3))
    ax.semilogx(Ls,cfs(U*Ls/nu)*1e3,'k-',label='smooth plate')
    for ks,c,l in ((30e-6,'r','--'),(150e-6,'b','-.'),(300e-6,'c',':')): ax.semilogx(Ls,np.maximum(cfr(Ls,ks),cfs(U*Ls/nu))*1e3,color=c,ls=l,label=r'rough, $k_s=%d\ \mu$m'%(ks*1e6))
    ax.set_xlabel(r'plate length $L$ (m) at $U=12$ m/s'); ax.set_ylabel(r'mean skin friction $C_f\times10^3$'); ax.legend(fontsize=8,loc='upper right'); fig.tight_layout(); fs.save(fig,'ch30_more6_hull',params=dict(U=U,nu=nu))
def inner(yp,kap=0.41):
    # Spalding implicit law of the wall: y+ = u+ + exp(-kB)(exp(k u+)-1-k u+-(k u+)^2/2-(k u+)^3/6)
    B=5.0; yp=np.atleast_1d(yp); out=[]
    for y in yp:
        f=lambda u: u+np.exp(-kap*B)*(np.exp(kap*u)-1-kap*u-(kap*u)**2/2-(kap*u)**3/6)-y
        out.append(brentq(f,0,60))
    return np.array(out)
def fig_cf():
    kap=0.41; Pi=0.55; W=lambda e: 2*np.sin(np.pi*e/2)**2
    def prof(dp,n=600):
        yp=np.concatenate([np.linspace(0,30,200,endpoint=False),np.geomspace(30,dp,n)]); u=inner(yp)+2*Pi/kap*W(yp/dp)*(1/1.0)-0*yp; return yp,u
    # Coles: u+ = inner(y+) + (Pi/kap) W(y/delta) , W=2 sin^2(pi y/2delta); with wake term (2Pi/kap)sin^2 = (Pi/kap) W
    def one(dp):
        yp=np.concatenate([np.linspace(0,30,200,endpoint=False),np.geomspace(30,dp,1500)]); u=inner(yp)+(Pi/kap)*W(yp/dp); ue=u[-1]; r=u/ue
        th=np.trapezoid(r*(1-r),yp); ds=np.trapezoid(1-r,yp); return 2/ue**2,ue*th,ue*ds,dp
    dps=np.geomspace(200,3e5,40); res=np.array([one(d) for d in dps]); Cf,Reth,Reds,dp=res.T
    print('log-law+wake (Spalding inner, kappa=0.41, Pi=0.55): Re_theta, Cf, H, Re_tau')
    for t in (1000,3000,10000,30000):
        i=np.argmin(abs(Reth-t)); print('  %6.0f  %.5f  H=%.3f  Re_tau=%.0f'%(Reth[i],Cf[i],Reds[i]/Reth[i],dp[i]))
    c17=0.0450*(7/72)**0.25*Reth**-0.25; sch=0.455/np.log10(Reth*0+1)**0 # placeholder
    print('power-law (1/7) Cf = %.4f Re_theta^-1/4 (from Blasius tau_w=0.0225 rho U^2 (nu/U delta)^1/4 and theta=7 delta/72)'%(0.0450*(7/72)**0.25))
    for t in (1000,3000,10000,30000):
        i=np.argmin(abs(Reth-t)); print('  Re_theta=%.0f: log-law/power-law = %.3f'%(Reth[i],Cf[i]/c17[i]))
    # Re_x from integrating dRe_x = 2/Cf dRe_theta from Re_theta0=300 (Re_x0 assumed 0 at Re_theta0 - arbitrary)
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); ax[0].loglog(Reth,Cf,'k-',label='log law + wake'); ax[0].loglog(Reth,c17,'r--',label=r'$1/7$ power law'); ax[0].set_xlabel(r'$Re_\theta$'); ax[0].set_ylabel(r'$C_f$'); ax[0].legend(fontsize=8,loc='upper right')
    ax[1].semilogx(Reth,Cf/c17,'k-'); ax[1].axhline(1,color='grey',ls=':'); ax[1].set_xlabel(r'$Re_\theta$'); ax[1].set_ylabel(r'$C_f$(log law + wake)$/C_f$(power law)'); ax[0].text(.05,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.05,.1,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch30_more6_cf',params=dict(kappa=kap,Pi=Pi,B=5.0))
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.hstack([2,np.ones(N-1),2])*(-1)**np.arange(N+1); X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D=D-np.diag(D.sum(1)); return D,x
def os_maxc(Re,al,N=96):
    D,x=cheb(N); D2=D@D; D4=D2@D2; I=np.eye(N+1); U=1-x**2; Upp=-2*I[0]*0-2*np.ones(N+1)
    M=D2-al**2*I; L=(np.diag(U))@M-np.diag(Upp)-(M@M)/(1j*al*Re)
    # clamped BCs: v=0 at both ends (rows 0,N), Dv=0 (rows 1,N-1)
    M=M.astype(complex); 
    L[0,:]=0;L[0,0]=1; L[N,:]=0;L[N,N]=1; L[1,:]=D[0,:]; L[N-1,:]=D[N,:]; M[0,:]=0;M[N,:]=0;M[1,:]=0;M[N-1,:]=0
    w=sl.eig(L,M,right=False); w=w[np.isfinite(w)&(np.abs(w)<10)]; i=np.argmax(w.imag); return w[i]
def fig_os():
    ev=os_maxc(10000,1.0); print('Re=1e4, alpha=1: most unstable c = %.6f %+.6fi (known reference value 0.23753 + 0.00374i)'%(ev.real,ev.imag))
    # critical Re
    al=1.02; g=lambda Re: os_maxc(Re,al).imag; Rc=brentq(g,4000,8000,xtol=1.); print('alpha=1.02: Im c=0 at Re=%.0f'%Rc)
    # minimise over alpha
    from scipy.optimize import minimize_scalar
    def Rneut(a): 
        try: return brentq(lambda R: os_maxc(R,a,64).imag,4000,9000,xtol=0.5)
        except Exception: return np.nan
    r=minimize_scalar(Rneut,bounds=(0.98,1.06),method='bounded',options=dict(xatol=1e-4)); print('critical: Re_c=%.1f at alpha_c=%.4f ; c_r there=%.4f'%(r.fun,r.x,os_maxc(r.fun,r.x).real))
    als=np.array([0.8,0.85,0.9,0.95,1.0,1.02,1.04,1.05]); # neutral curve
    up=[];lo=[]
    for a in als:
        # lower branch: Re where Im c turns positive scanning upward; upper branch similarly
        Rs=np.geomspace(2000,4e5,200); im=[os_maxc(R,a,64).imag for R in Rs]; pos=np.where(np.array(im)>0)[0]
        if len(pos)==0: lo.append(np.nan); up.append(np.nan); continue
        i0,i1=pos[0],pos[-1]; lo.append(brentq(lambda R:os_maxc(R,a,64).imag,Rs[i0-1],Rs[i0],xtol=2)); up.append(brentq(lambda R:os_maxc(R,a,64).imag,Rs[i1],Rs[min(i1+1,len(Rs)-1)],xtol=2) if i1<len(Rs)-1 else np.nan)
        print('alpha=%.2f  lower-branch Re=%.0f  upper-branch Re=%s'%(a,lo[-1],'%.0f'%up[-1] if np.isfinite(up[-1]) else '>2e5'),flush=True)
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); m=np.isfinite(up); xs=np.concatenate([np.array(lo),np.array(up)[m][::-1]]); ys=np.concatenate([als,als[m][::-1]]); ax[0].loglog(xs,ys,'k-o',ms=3,label='neutral curve'); ax[0].plot([r.fun],[r.x],'r*',ms=9,label=r'critical point $Re_c=%.0f$'%r.fun); ax[0].set_xlabel(r'Reynolds number $Re=U_ch/\nu$'); ax[0].set_ylabel(r'streamwise wavenumber $\alpha h$'); ax[0].legend(fontsize=8,loc='upper right')
    Rs=np.linspace(3000,12000,40); ax[1].plot(Rs,[os_maxc(R,al,64).imag*1e3 for R in Rs],'k-'); ax[1].axhline(0,color='grey',ls=':'); ax[1].axvline(Rc,color='r',ls='--'); ax[1].set_xlabel(r'Reynolds number $Re$'); ax[1].set_ylabel(r'$\alpha h\,c_i\times10^3$ (growth rate, $\alpha h=1.02$)' if False else r'$c_i\times10^3$ at $\alpha h=1.02$')
    ax[0].text(.45,.5,'(a)',transform=ax[0].transAxes); ax[1].text(.05,.9,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch30_more6_os',params=dict(N=96,profile='plane Poiseuille U=1-y^2'))

def fig_trunc():
    kap=0.41; Pi=0.55; W=lambda e: 2*np.sin(np.pi*e/2)**2; dp=1081.
    yp=np.concatenate([np.linspace(0,30,300,endpoint=False),np.geomspace(30,dp,3000)]); u=inner(yp)+(Pi/kap)*W(yp/dp); ue=u[-1]; r=u/ue
    ds=np.trapezoid(1-r,yp); th=np.trapezoid(r*(1-r),yp); print('profile: Re_tau=%.0f Ue+=%.2f Cf=%.5f ; delta*+=%.1f theta+=%.1f H=%.4f'%(dp,ue,2/ue**2,ds,th,ds/th))
    ymins=np.array([3,5,10,15,20,30,50,100]); out=[]
    for ym in ymins:
        m=yp>=ym; i0=np.argmax(m); yy=yp[m]; rr=r[m]
        # (a) linear fill below ym (U proportional to y)
        dsa=np.trapezoid(1-rr,yy)+ym-0.5*ym*r[i0]; tha=np.trapezoid(rr*(1-rr),yy)+np.trapezoid((r[i0]*np.linspace(0,1,50))*(1-r[i0]*np.linspace(0,1,50)),np.linspace(0,ym,50))
        # (b) integrate from ym only, missing region ignored
        dsb=np.trapezoid(1-rr,yy); thb=np.trapezoid(rr*(1-rr),yy)
        out.append((dsa/ds-1,tha/th-1,(dsa/tha)/(ds/th)-1,dsb/ds-1,thb/th-1,(dsb/thb)/(ds/th)-1))
        print('y+_min=%3d: linear fill: d* %+.1f%% theta %+.1f%% H %+.1f%% | ignore: d* %+.1f%% theta %+.1f%% H %+.1f%%'%((ym,)+tuple(100*np.array(out[-1]))))
    o=100*np.array(out); fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.semilogx(ymins,o[:,0],'k-o',ms=3,label=r'$\delta^*$ (linear fill)'); ax.semilogx(ymins,o[:,1],'r--s',ms=3,label=r'$\theta$ (linear fill)'); ax.semilogx(ymins,o[:,2],'b-.^',ms=3,label=r'$H$ (linear fill)'); ax.semilogx(ymins,o[:,3],'c:o',ms=3,label=r'$\delta^*$ (region ignored)'); ax.semilogx(ymins,o[:,4],'m-.s',ms=3,label=r'$\theta$ (region ignored)')
    ax.axhline(0,color='grey',ls=':'); ax.set_xlabel(r'lowest measured point $y^+_{min}$'); ax.set_ylabel(r'error of integral parameter (\%)'); ax.legend(fontsize=7,loc='lower left'); fig.tight_layout(); fs.save(fig,'ch30_more6_trunc',params=dict(Re_tau=dp,kappa=kap,Pi=Pi))
def fig_law():
    kap=0.41; B=5.0; f=lambda y: np.log(y)/kap+B-y; yc=brentq(f,5,30); print('intersection of u+=y+ and u+=ln(y+)/kappa+B: y+=%.3f, u+=%.3f'%(yc,yc))
    yp=np.logspace(-1,3.5,300); us=inner(yp); lin=yp; lg=np.log(yp)/kap+B
    for y in (1,5,11.06,30,100,300): print('y+=%.1f: Spalding %.3f linear %.3f log %.3f'%(y,inner(y)[0],y,np.log(y)/kap+B))
    mx=max(abs(np.where(yp<yc,lin,lg)-us)); print('max |piecewise - Spalding| = %.2f at y+=%.1f'%(mx,yp[np.argmax(abs(np.where(yp<yc,lin,lg)-us))]))
    fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.semilogx(yp,us,'k-',label='Spalding fit'); ax.semilogx(yp[yp<30],lin[yp<30],'r--',label=r'$u^+=y^+$'); ax.semilogx(yp[yp>8],lg[yp>8],'b-.',label=r'$u^+=\ln y^+/\kappa+B$'); ax.axvline(yc,color='grey',ls=':')
    ax.set_xlabel(r'$y^+$'); ax.set_ylabel(r'$U^+$'); ax.set_ylim(0,25); ax.legend(fontsize=8,loc='upper left'); fig.tight_layout(); fs.save(fig,'ch30_more6_law',params=dict(kappa=kap,B=B))
    # pipe: laminar vs turbulent
    for Re in (1e4,1e5,1e6):
        g=lambda f: 1/np.sqrt(f)-(2*np.log10(Re*np.sqrt(f))-0.8); ft=brentq(g,1e-4,0.1); fb=0.3164*Re**-0.25; fl=64/Re
        print('Re_D=%.0e: Prandtl f=%.5f  Blasius f=%.5f  laminar f=%.2e ; turbulent/laminar wall shear at same bulk velocity = %.1f ; u_tau/U_b=%.4f'%(Re,ft,fb,fl,ft/fl,np.sqrt(ft/8)))
    Re=1e5; D=0.05; nu=1e-6; U=Re*nu/D; f=brentq(lambda f: 1/np.sqrt(f)-(2*np.log10(Re*np.sqrt(f))-0.8),1e-4,0.1); tau=f/8*1000*U**2; dp_l=64/Re*0.5*1000*U**2/D; dp_t=f*0.5*1000*U**2/D
    print('water D=%.2f m Re=%.0e U=%.2f m/s: tau_w=%.2f Pa (u_tau=%.4f m/s, delta_nu=%.1f um); dp/L turbulent %.1f Pa/m vs laminar formula %.2f Pa/m'%(D,Re,U,tau,np.sqrt(tau/1000),nu/np.sqrt(tau/1000)*1e6,dp_t,dp_l))
if __name__=='__main__':
    for a in sys.argv[1:]: {'hull':fig_hull,'cf':fig_cf,'os':fig_os,'trunc':fig_trunc,'law':fig_law}[a]()
