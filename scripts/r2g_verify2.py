# Verification numbers for notes/onenote/r2g.tex (second part)
import numpy as np
from scipy.optimize import brentq, fsolve
from scipy.integrate import solve_ivp, quad
# Galerkin precise
exec(open('scripts/r2g_verify.py').read().split('# ---- ch27 jq-5')[0].split('# ---- ch27 jq-1')[0])
import sympy as sp
from scipy.optimize import minimize_scalar
z=sp.symbols('z'); k=sp.symbols('k',positive=True)
def galerkin(n):
    Wb=[(1-z**2)**2*z**(2*i) for i in range(n)]; Tb=[(1-z**2)*z**(2*i) for i in range(n)]
    ip=lambda f,g:sp.integrate(f*g,(z,-1,1))
    L2=lambda W:sp.diff(W,z,4)-2*k**2*sp.diff(W,z,2)+k**4*W
    T2=lambda T:sp.diff(T,z,2)-k**2*T
    Aw=sp.Matrix(n,n,lambda i,j:ip(Wb[i],L2(Wb[j]))); Bw=sp.Matrix(n,n,lambda i,j:ip(Wb[i],Tb[j])*k**2)
    At=sp.Matrix(n,n,lambda i,j:-ip(Tb[i],T2(Tb[j]))); Ct=sp.Matrix(n,n,lambda i,j:ip(Tb[i],Wb[j]))
    return sp.lambdify(k,Aw.inv()*Bw*At.inv()*Ct,'numpy')
for n in (1,2,3):
    G=galerkin(n); R=lambda kk:1/np.linalg.eigvals(np.array(G(kk),dtype=float)).real.max()
    r=minimize_scalar(R,bounds=(1,3),method='bounded'); print('Galerkin n=%d Ra_c(depth)=%.2f kd=%.3f'%(n,16*r.fun,2*r.x))
# free-free exact
print('free-free 27pi^4/4=%.2f'%(27*np.pi**4/4))
# imperfect bifurcation
r=1.0; h=np.linspace(0,1,2001)
hc=2*r**1.5/(3*np.sqrt(3)); print('imperfect fold h_c=%.4f'%hc)
for hh in (0.2,0.3849,0.5):
    print(hh,np.sort(np.roots([-1,0,r,hh]).real[np.abs(np.roots([-1,0,r,hh]).imag)<1e-9]))
# ---- ch28 compressible vortex sheet
def F(sig,M):
    a=1j*sig-M/2; return (a**2/np.sqrt(1-a**2)).real
for M in (0.5,1,2,2.5,2.8,2.83,3):
    s=np.linspace(1e-4,1.0,20000); v=np.array([F(x,M) for x in s]); idx=np.where(np.sign(v[:-1])!=np.sign(v[1:]))[0]
    print('M=%.2f sign changes at sigma='%M,[round(brentq(F,s[i],s[i+1],args=(M,)),4) for i in idx])
print('2sqrt2=',2*np.sqrt(2))
# incompressible limit sigma=k dU/2 -> 1/2 *? with dU=M and c=1,k=1 : M/2
# ---- rocket
g_=1.2;R=8.314/0.022;T0=3500;p0=70e5;pe=1e5;g0=9.80665
ve=np.sqrt(2*g_/(g_-1)*R*T0*(1-(pe/p0)**((g_-1)/g_)));print('ve=%.0f m/s Isp=%.0f s'%(ve,ve/g0))
Me=np.sqrt(2/(g_-1)*((p0/pe)**((g_-1)/g_)-1));ARatio=(1/Me)*((2/(g_+1))*(1+(g_-1)/2*Me**2))**((g_+1)/(2*(g_-1)))
print('Me=%.2f Ae/At=%.1f'%(Me,ARatio))
Gam=np.sqrt(g_)*(2/(g_+1))**((g_+1)/(2*(g_-1)));print('Gamma=%.4f'%Gam)
cstar=np.sqrt(R*T0)/Gam;print('c*=%.0f m/s'%cstar)
# vacuum: pe->0 limit
print('ve_max=%.0f'%np.sqrt(2*g_/(g_-1)*R*T0))
# ---- tsunami
gg=9.81
for H in (4000,100,10): print('H=%d c=%.1f m/s=%.0f km/h'%(H,np.sqrt(gg*H),3.6*np.sqrt(gg*H)))
print('Green amp factor 4000->10: %.2f ; 4000->50: %.2f'%((4000/10)**.25,(4000/50)**.25))
print('wavelength T=15min H=4000: %.0f km; T=15min at 10 m: %.1f km'%(np.sqrt(gg*4000)*900/1e3,np.sqrt(gg*10)*900/1e3))
print('Pacific crossing 8000 km at 200 m/s: %.1f h'%(8e6/200/3600))
# ---- Foucault
Om=7.2921e-5
for lat in (48.85,30,90,0):
    f=2*Om*np.sin(np.radians(lat)); print('lat %.2f: f=%.3e Tinertial=%.2f h  Foucault=%.2f h'%(lat,f,2*np.pi/f/3600 if f else np.inf,(2*np.pi/(Om*np.sin(np.radians(lat))))/3600 if lat else np.inf))
f=2*Om*np.sin(np.radians(45)); print('inertial radius u=0.3 m/s lat45: %.0f m'%(0.3/f), 'T=%.1f h'%(2*np.pi/f/3600))
# ---- sonic boom
M=2;h=10e3;mu=np.degrees(np.arcsin(1/M));print('mu=%.1f deg, horizontal lag %.1f km'%(mu,h/np.tan(np.radians(mu))/1e3))
c=300.;print('time delay %.1f s after overhead passage (u=%.0f m/s)'%(h/np.tan(np.radians(mu))/(M*c),M*c))
print('carpet: boom heard along track, width ~ 2*h*tan..; ground speed 600 m/s')
# ---- raindrop
rho=1.2;rhow=1000.;nu=1.5e-5;gg=9.81
def vt(d):
    f=lambda u:(rhow-rho)*gg*np.pi*d**3/6-0.5*rho*u**2*np.pi*d**2/4*(24/(u*d/nu)*(1+0.15*(u*d/nu)**0.687))
    u=brentq(f,1e-3,50);return u,u*d/nu
for d in (0.1e-3,0.5e-3,1e-3,2e-3):
    u,Re=vt(d);print('d=%.1f mm vt=%.2f m/s Re=%.0f'%(d*1e3,u,Re))
print('Stokes d=0.1mm: %.2f'%((rhow-rho)*gg*(1e-4)**2/(18*1.8e-5)))
# ---- Rayleigh collapse
rho=998;dp=1.0e5-2339;R0=1e-3
def rhs(t,y):
    R,Rd=y; return [Rd,(-dp/rho-1.5*Rd**2)/R]  # collapse of empty cavity in pressure dp
# integrate with Rdot from energy: Rdot^2=(2/3)dp/rho((R0/R)^3-1)
def Rd(R): return -np.sqrt(2/3*dp/rho*((R0/R)**3-1))
t=quad(lambda R:-1/Rd(R),1e-9*R0,R0)[0]; print('collapse time numeric=%.4e; 0.9147 R0 sqrt(rho/dp)=%.4e'%(t,0.9147*R0*np.sqrt(rho/dp)))
print('wall speed at R=R0/10: %.0f m/s; at R/R0=0.01: %.0f'%(-Rd(R0/10),-Rd(R0/100)))
