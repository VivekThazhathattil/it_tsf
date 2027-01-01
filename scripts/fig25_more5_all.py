import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
g=9.81
# ---- Q1 flow net Rankine oval
U,q,a=1.0,2.0,1.0
psi=lambda x,y:U*y+q/(2*np.pi)*(np.arctan2(y,x+a)-np.arctan2(y,x-a))
phi=lambda x,y:U*x+q/(4*np.pi)*np.log(((x+a)**2+y**2)/((x-a)**2+y**2))
xs=a*np.sqrt(1+q/(np.pi*U*a)); b=brentq(lambda b:U*b-q/(2*np.pi)*(np.pi-2*np.arctan(b/a)),1e-6,5)
def vel(x,y):
    u=U+q/(2*np.pi)*((x+a)/((x+a)**2+y**2)-(x-a)/((x-a)**2+y**2)); v=q/(2*np.pi)*(y/((x+a)**2+y**2)-y/((x-a)**2+y**2)); return u,v
print('Q1 xs',xs,'b',b,'umax shoulder',vel(0,b), 'Cp', 1-np.hypot(*vel(0,b))**2/U**2)
# speed from streamline spacing at x=0 far from body: psi difference over distance
dpsi=0.1; y1=brentq(lambda y:psi(0,y)-1.0,b,10); y2=brentq(lambda y:psi(0,y)-1.1,b,10)
print(' spacing speed',dpsi/(y2-y1),'exact at mid',vel(0,(y1+y2)/2)[0],'y1,y2',y1,y2)
# along y axis, u at y=2
print(' u(0,2)',vel(0,2.0), 'Cp',1-np.hypot(*vel(0,2.0))**2)
X,Y=np.meshgrid(np.linspace(-3.5,3.5,500),np.linspace(-2.5,2.5,400))
fig,ax=plt.subplots(figsize=(6.2,3.8))
lv=np.arange(-2.5,2.51,0.25); ax.contour(X,Y,psi(X,Y),levels=lv,colors='b',linestyles='-',linewidths=0.8)
ax.contour(X,Y,psi(X,Y),levels=[0],colors='k',linewidths=1.6)
ax.contour(X,Y,phi(X,Y),levels=np.arange(-3.5,3.6,0.25),colors='r',linestyles='--',linewidths=0.8)
ax.plot([-xs,xs],[0,0],'ko',ms=4); ax.plot([-a,a],[0,0],'g^',ms=5)
ax.set_aspect('equal'); ax.set_xlim(-3.5,3.5); ax.set_ylim(-2.5,2.5); ax.set_xlabel('$x$ (m)'); ax.set_ylabel('$y$ (m)')
fig.tight_layout(); fs.save(fig,'ch25_more5_flownet',params=dict(U=U,q=q,a=a))
# ---- Q2 aliasing
fs_=1.0; T=1024.; t=np.arange(0,T,1/fs_); tf=np.arange(0,T,1/16.)
comps=[(0.08,1.0,0.3),(0.25,0.5,1.1),(0.70,0.4,2.0)]
sig=lambda tt:sum(A*np.cos(2*np.pi*f*tt+ph) for f,A,ph in comps)
x=sig(t); xf=sig(tf)
def psd(x,fs):
    n=len(x); w=np.hanning(n); X=np.fft.rfft((x-x.mean())*w); return np.fft.rfftfreq(n,1/fs), 2*np.abs(X)**2/(fs*np.sum(w**2))
f1,P1=psd(x,fs_); f2,P2=psd(xf,16.)
for f,A,ph in comps: print('Q2 f',f,'lambda',g/(2*np.pi*f**2),'T',1/f)
print(' alias freq of 0.7 at 1 Hz sampling', abs(0.7-round(0.7/fs_)*fs_),'lambda alias',g/(2*np.pi*0.3**2))
print(' peak in 1Hz psd',f1[np.argmax(P1[f1>0.2])+np.sum(f1<=0.2)], 'peaks', f1[[i for i in range(1,len(P1)-1) if P1[i]>P1[i-1] and P1[i]>P1[i+1] and P1[i]>1e-3*P1.max()]])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].semilogy(f2[f2<2],P2[f2<2],'k-',label='16 Hz sampling'); ax[0].semilogy(f1,P1,'r--',label='1 Hz sampling')
ax[0].axvline(0.5,c='0.5',lw=0.8); ax[0].set_ylim(1e-6,1e3); ax[0].set_xlabel('frequency (Hz)'); ax[0].set_ylabel('spectral density (m$^2$/Hz)'); ax[0].legend(loc='upper right')
tt=np.linspace(0,12,2000); ax[1].plot(tt,sig(tt),'k-',lw=0.8,label='true record'); ax[1].plot(t[:13],x[:13],'ro',ms=4,label='1 Hz samples')
ax[1].plot(tt,0.4*np.cos(2*np.pi*0.3*tt-2.0*0-0)*0,alpha=0); ax[1].set_xlabel('$t$ (s)'); ax[1].set_ylabel('elevation $\\eta$ (m)'); ax[1].legend(loc='upper right',ncol=2)
ax[1].set_ylim(-3,3)
fig.tight_layout(); fs.save(fig,'ch25_more5_alias',params=dict(comps=comps))
# ---- Q3 Thomson polygons
def f(z,G=1.0):
    n=len(z); d=z[:,None]-z[None,:]; np.fill_diagonal(d,1); iv=1/d; np.fill_diagonal(iv,0); return np.conj(G/(2j*np.pi)*iv.sum(1))
def maxre(N,R=1.0,G=1.0):
    Om=G*(N-1)/(4*np.pi*R**2); z0=R*np.exp(2j*np.pi*np.arange(N)/N)
    def F(s):
        z=s[:N]+1j*s[N:]; w=f(z,G)+0j; w=w-1j*Om*z; return np.concatenate([w.real,w.imag])
    s0=np.concatenate([z0.real,z0.imag]); r0=F(s0); J=np.zeros((2*N,2*N)); e=1e-6
    for i in range(2*N): d=np.zeros(2*N); d[i]=e; J[:,i]=(F(s0+d)-F(s0-d))/(2*e)
    ev=np.linalg.eigvals(J); return np.abs(r0).max(),ev.real.max()
for N in range(2,11): r,m=maxre(N); print('Q3 N',N,'residual %.1e'%r,'max Re lambda %.4f'%m)
def run(N,eps=1e-3,T=60.,G=1.0,R=1.0):
    Om=G*(N-1)/(4*np.pi*R**2); rng=np.random.default_rng(1); z0=R*np.exp(2j*np.pi*np.arange(N)/N)+eps*(rng.standard_normal(N)+1j*rng.standard_normal(N))
    def rhs(t,s): z=s[:N]+1j*s[N:]; w=f(z,G); return np.concatenate([w.real,w.imag])
    sol=solve_ivp(rhs,[0,T],np.concatenate([z0.real,z0.imag]),rtol=1e-11,atol=1e-12,t_eval=np.linspace(0,T,600)); z=sol.y[:N]+1j*sol.y[N:]
    return sol.t,np.abs(z-z.mean(0)).max(0)-0*1, np.max(np.abs(np.abs(z-z.mean(0))-R),axis=0)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for N,c,ls in [(3,'k','-'),(6,'r','--'),(7,'b','-.'),(8,'c',':'),(9,'m',(0,(5,1,1,1,1,1)))]:
    tt_,_,dev=run(N); ax[0].semilogy(tt_*np.pi*1.0/(2*np.pi*(N-1)/(4*np.pi)*np.pi/ np.pi*np.pi) if False else tt_,dev,c=c,ls=ls,label='$N=%d$'%N); print(' N',N,'final dev',dev[-1])
ax[0].set_xlabel('$t\\,\\Gamma/R^2$'); ax[0].set_ylabel('max radial deviation $|r_j-R|/R$'); ax[0].legend(ncol=3,loc='lower right',fontsize=8); ax[0].set_ylim(1e-5,10)
Ns=np.arange(2,11); mr=[max(maxre(N)[1],1e-6) for N in Ns]; ax[1].semilogy(Ns,mr,'ko-'); ax[1].set_xlabel('number of vortices $N$'); ax[1].set_ylabel('largest growth rate $\\sigma R^2/\\Gamma$'); ax[1].set_ylim(5e-7,3)
fig.tight_layout(); fs.save(fig,'ch25_more5_thomson',params=dict(eps=1e-3))
# ---- Q4 sphere vs cylinder
th=np.linspace(0,np.pi,2001); Cpc=1-4*np.sin(th)**2; Cps=1-2.25*np.sin(th)**2
Dc=0.5*np.trapezoid(Cpc*np.cos(th),th); Ds=0.5*np.trapezoid(Cps*np.cos(th)*np.sin(th),th)*2/1
print('Q4 drag cyl (cos int)',np.trapezoid(Cpc*np.cos(th),th),'sphere (cos sin int)',np.trapezoid(Cps*np.cos(th)*np.sin(th),th))
pinf=101325+1000*9.81*2; pv=2340.; 
for nm,cpm in [('sphere',-1.25),('cyl',-3.0)]: print(nm,'U_cav',np.sqrt(2*(pinf-pv)/(-cpm*1000)),'p_inf',pinf)
# check sphere potential satisfies BC and Laplace numerically
a_=1.0; r=1.0; print(' sphere vr at r=a',np.cos(0.7)*(1-a_**3/r**3),' tangential ',-np.sin(0.7)*(1+a_**3/(2*r**3)))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2)); thd=np.degrees(th)
ax[0].plot(thd,Cpc,'k-',label='cylinder $1-4\\sin^2\\theta$'); ax[0].plot(thd,Cps,'r--',label='sphere $1-\\frac{9}{4}\\sin^2\\theta$'); ax[0].set_xlabel('angle from front stagnation point $\\theta$ (deg)'); ax[0].set_ylabel('$C_p$'); ax[0].legend(loc='upper center'); ax[0].set_xlim(0,180); ax[0].set_ylim(-3.5,1.3)
U_=np.linspace(0,20,200); ax[1].plot(U_,(pinf+0*U_-0.5*1000*U_**2*1.25)/1e3,'r--',label='sphere, $p_{min}$'); ax[1].plot(U_,(pinf-0.5*1000*U_**2*3.0)/1e3,'k-',label='cylinder, $p_{min}$'); ax[1].axhline(pv/1e3,c='b',ls='-.',label='vapour pressure'); ax[1].set_ylim(-60,125)
ax[1].set_xlabel('speed $U$ (m/s)'); ax[1].set_ylabel('minimum surface pressure (kPa)'); ax[1].legend(loc='lower left')
fig.tight_layout(); fs.save(fig,'ch25_more5_sphere',params=dict(pinf=pinf,pv=pv))
