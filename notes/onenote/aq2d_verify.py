import numpy as np, sympy as sp, scipy.linalg as sl
np.random.seed(1)
# A3: exact solutions and nonlinear term
x,y,t,nu,r=sp.symbols('x y t nu r',positive=True)
U0=sp.symbols('U0')
u=U0*sp.erfc(y/(2*sp.sqrt(nu*t)))
print('Stokes 1st: residual',sp.simplify(sp.diff(u,t)-nu*sp.diff(u,y,2)),' advective u*u_x = 0 (parallel)')
G=sp.symbols('Gamma')
ut=G/(2*sp.pi*r)*(1-sp.exp(-r**2/(4*nu*t)))
res=sp.simplify(sp.diff(ut,t)-nu*(sp.diff(ut,r,2)+sp.diff(ut,r)/r-ut/r**2))
print('Lamb-Oseen azimuthal momentum residual',res)
print('Lamb-Oseen u.grad u radial = -ut^2/r != 0; dp/dr=rho ut^2/r')
# B1 line vortex / shear
Gam=1.0
print('line vortex w = 1/r d(r u)/dr =',sp.simplify(sp.diff(r*Gam/(2*sp.pi*r),r)/r))
# Couette: omega=-S, no closed streamlines; Q for Lamb-Oseen at core
Gm,a=1.0,1.0
def lo(rr,tt=1,nu_=0.05): return Gm/(2*np.pi*rr)*(1-np.exp(-rr**2/(4*nu_*tt)))
rr=np.linspace(1e-3,3,3000); ut_=lo(rr); 
# Q = 0.5(Omega^2 - S^2) in 2D: omega=u'+u/r, strain rate Srr=du/dr-u/r ... S_theta r = 0.5(du/dr-u/r)
du=np.gradient(ut_,rr); w=du+ut_/rr; s=0.5*(du-ut_/rr)
Q=0.5*(0.5*w**2/1 - 2*s**2)  # Omega_ij Omega_ij = w^2/2 ; S_ij S_ij=2 s^2 ; Q=0.5(OO-SS)
print('Lamb-Oseen Q>0 for r<',rr[np.where(Q>0)[0][-1]],' core radius ~',2.24*np.sqrt(4*0.05*0.25)) 
# pressure drop: p_inf-p0 = rho int ut^2/r dr
dp=np.trapz(ut_**2/rr,rr); print('p_inf-p(0)/rho (Gamma=1,nu=.05,t=1, r<=3 truncation)',dp)
# D1 backward heat
nu_=1.0; s0=1.0
print('Gaussian var s0^2=1: backward blow-up at t=',s0**2/(2*nu_))
for k in (1,5,20): print('mode k',k,'growth exp(nu k^2 t) t=0.1:',np.exp(nu_*k**2*0.1))
print('1e-16 noise at k=20 after t=0.1:',1e-16*np.exp(400*0.1))
# numerical backward heat on grid
N=64; xg=np.linspace(0,2*np.pi,N,endpoint=False); f=np.exp(-((xg-np.pi)**2)/(2*0.5**2)); fh=np.fft.fft(f); kk=np.fft.fftfreq(N,1/N)
tf=0.02; fw=np.fft.ifft(fh*np.exp(-kk**2*tf)).real
fb=np.fft.ifft(np.fft.fft(fw)*np.exp(kk**2*tf)).real; print('forward-backward roundtrip err t=.02',np.abs(fb-f).max())
fn=fw+1e-8*np.random.randn(N); fb=np.fft.ifft(np.fft.fft(fn)*np.exp(kk**2*tf)).real; print('with 1e-8 noise',np.abs(fb-f).max())
tf=0.1; fw=np.fft.ifft(fh*np.exp(-kk**2*tf)).real; fn=fw+1e-8*np.random.randn(N); fb=np.fft.ifft(np.fft.fft(fn)*np.exp(kk**2*tf)).real; print('t=.1 noise 1e-8 err',np.abs(fb-f).max(), 'max exp',np.exp(32**2*tf))
# D2 conservative vs nonconservative Burgers
def run(cons):
    N=400;L=2.0;dx=L/N;xg=(np.arange(N)+.5)*dx
    u=np.where(xg<0.5,1.0,0.0); dt=0.4*dx;T=0.6;n=int(T/dt)
    for _ in range(n):
        if cons:
            f=0.5*u**2; F=f[:-1].copy(); F=np.concatenate([[f[0]],F])  # upwind flux at i-1/2 (u>=0)
            Fr=np.concatenate([F[1:],[f[-1]]]); u=u-dt/dx*(Fr-F)
        else:
            du=np.concatenate([[0],u[1:]-u[:-1]]); u=u-dt/dx*u*du
    return xg,u
for c in (True,False):
    xg,u=run(c); pos=xg[np.argmin(np.abs(u-0.5))]; print('cons' if c else 'nonc','shock at',pos,'exact',0.5+0.5*0.6)
# Euler eq. count
print('unknowns 3D compressible: rho,u,v,w,p,T or E = 7 with EOS+energy; eqs 5 + EOS(1) + caloric(1)')
# D3 Thom's formula on Poiseuille
for h in (0.1,0.05,0.025,0.0125):
    yv=np.arange(0,1+h/2,h); psi=yv**2/2-yv**3/3  # u=dpsi/dy = y-y^2, wall at 0 u=0, psi(0)=0 ; channel [0,1], u=y(1-y) centerline sym psi'(1)? ok
    psi=yv**2/2-yv**3/3
    # omega = -d2psi/dy2 = -(1-2y); at wall y=0 -> -1
    om_thom=-2*(psi[1]-psi[0])/h**2
    om_thom2=-(7*psi[0]-8*psi[1]+psi[2])/(2*h**2)   # 2nd order variant with psi_y=0 
    print('h',h,'Thom err',abs(om_thom+1),'2nd-order err',abs(om_thom2+1))
# pressure wall BC dp/dx = nu u_yy at wall: u=y(1-y): u_yy=-2 => dp/dx=-2 nu, consistent with G=2nu
# D4 clamped
for nb in (4,2):
    n=40;h=1/n;D=np.zeros((n+1,n+1))
    A=np.zeros((n+1,n+1))
    for i in range(2,n-1): A[i,i-2:i+3]=[1,-4,6,-4,1]
    rows=[0,1,n-1,n] if nb==4 else [0,n]
    print('4th order rows',len(range(2,n-1)),'BC rows',nb)
# E1 Kolmogorov scale growth exponents
print('jet: Re_L const -> eta/delta const, eta ~ x; wake: Re ~ x^-1/3, eta/delta ~ Re^-3/4 ~ x^{1/4}, delta~x^{1/3} -> eta ~ x^{7/12} =',7/12)
# numeric jet example
nu_a=1.5e-5; Uj=40; d=0.02; 
Uc=lambda x: 6.2*Uj*d/x  # centreline decay B_u~6.2 (quoted from memory) 
for xd in (10,30,60):
    x=xd*d; Ucx=Uc(x); rh=0.0875*x; Re=Ucx*rh/nu_a; eta_over=Re**-0.75  # eps~U^3/L
    print('x/d',xd,'Uc',Ucx,'r12',rh,'Re_L',Re,'eta/r12 (inertial)',eta_over,'eta mm',eta_over*rh*1e3)
# E2 production sign MC
n=200000; S=1.0; ell=0.1
v=np.random.randn(n)*0.5; l=np.abs(np.random.randn(n))*ell; # parcels arriving from y-l*sign(v)... displacement = v*tau
tau=0.2; dy=v*tau; up=-S*dy  # u'(y) = U(y-dy)-U(y) = -S dy
print('<u v> =',np.mean(up*v),'expected -S*tau*<v^2>',-S*tau*np.mean(v**2),'P=-<uv>S=',-np.mean(up*v)*S, 'rho_uv',np.corrcoef(up,v)[0,1])
# E3 wall units
rho=1.2;
for name,nu_,ut,L in [('lab channel air h=0.05',1.5e-5,0.6,0.05),('ABL 100m air',1.5e-5,0.3,100.0),('superpipe-like R=0.13 compressed air',1.5e-5/ 1,0.0,0.13)]:
    pass
nu_air=1.5e-5
print('lab: h=0.05 m, u_tau=0.5 -> delta_nu',nu_air/0.5,'m; Re_tau',0.05*0.5/nu_air)
print('ABL: delta=100 m, Re_tau=1e6 -> delta_nu=',100/1e6,'m; 0.2mm sensor ->',0.2e-3/(100/1e6),'+')
print('pipe: R=0.13, Re_tau=1e5 -> delta_nu=',0.13/1e5*1e6,'um; hot wire 0.2mm l+=',0.2e-3/(0.13/1e5))
print('DNS Re_tau=550 delta=1: dx+=10 -> nx',2*np.pi*550/10)
# E5 local isotropy in jet
for Re in (1e3,1e4,1e5):
    print('Re_L',Re,'L_C/eta ~ Re^{3/4} *(...) ; with S=U/L eps=U^3/L: L_C=L, so ratio eta/L_C=Re^-3/4=',Re**-0.75)
# F1 inertial oscillation
phi=np.deg2rad(45); Om=7.292e-5; f=2*Om*np.sin(phi); T=2*np.pi/f; print('f',f,'period h',T/3600,'sidereal/ (2 sin phi)', 23.934/(2*np.sin(phi)))
from scipy.integrate import solve_ivp
sol=solve_ivp(lambda t,s:[f*s[1],-f*s[0]],[0,T],[0.5,0.0],rtol=1e-10,atol=1e-12)
print('u(T)',sol.y[:,-1],'radius U/f km',0.5/f/1e3)
print('Ro=U/(fL) U=0.5 L=1e5 :',0.5/(f*1e5),' Ek=nu/(f H^2) nu=1e-6 H=50:',1e-6/(f*50**2))
# C1 CGL global modes
N=400; L=40; xg=np.linspace(-L,L,N); h=xg[1]-xg[0]
mu0=0.6;mu2=0.01; mu=mu0-mu2*xg**2*0+ (mu0-0.05*xg**2)  # mu(x)=2mu0-0.05x^2? keep simple below
mu=0.6-0.04*xg**2*0 -0.0*xg
mu=0.3-0.002*xg**2*1.0
cd=0.0; Uc_=2.0; gam=1+0j
D1=(np.diag(np.ones(N-1),1)-np.diag(np.ones(N-1),-1))/(2*h); D2=(np.diag(np.ones(N-1),1)-2*np.eye(N)+np.diag(np.ones(N-1),-1))/h**2
Lop=-Uc_*D1+np.diag(mu)+gam*D2
ev=np.linalg.eigvals(Lop); i=np.argmax(ev.real)
print('CGL: max local temporal rate mu(0)=',mu.max(),' global eigenvalue',ev[i], ' pure-advection-neutral?')
# absolute: local absolute growth rate omega0 = mu - U^2/(4 gamma)
print('local absolute growth rate max',(mu-Uc_**2/4).max())
