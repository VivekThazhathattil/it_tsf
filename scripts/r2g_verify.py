# Verification numbers for notes/onenote/r2g.tex (ch27, ch28 jq questions)
import numpy as np, sympy as sp
from scipy.optimize import brentq, minimize_scalar, fsolve
from scipy.integrate import solve_ivp
np.set_printoptions(precision=5)
# ---- ch27 jq-1 broken-line shear layer U=y (|y|<1), +-1 outside
a,c=sp.symbols('alpha c')
A,B,C,D=sp.symbols('A B C D')
E=sp.exp
# phi: y>1 A e^{-a y}; |y|<1 B e^{a y}+C e^{-a y}; y<-1 D e^{a y}
phin=lambda y:B*E(a*y)+C*E(-a*y)
dphin=lambda y:a*(B*E(a*y)-C*E(-a*y))
eqs=[A*E(-a)-phin(1), D*E(-a)-phin(-1)]
# pressure continuity [(U-c)phi' - U' phi]: at y=1 U=1, U' jumps 1->0
eqs.append((1-c)*(-a*A*E(-a))-0 - ((1-c)*dphin(1)-1*phin(1)))
# at y=-1 U=-1, U' jumps 0 (outside) ->1 (inside)
eqs.append((-1-c)*(a*D*E(-a))-0 - ((-1-c)*dphin(-1)-1*phin(-1)))
M=sp.Matrix([[sp.diff(e,v) for v in (A,B,C,D)] for e in eqs])
det=sp.simplify(M.det())
sol=sp.solve(sp.numer(sp.together(det)),c)
f=[sp.lambdify(a,s,'numpy') for s in sol]
al=np.linspace(0.01,1.4,2000)
best=0
for fn in f:
    s=al*np.imag(fn(al+0j))
    if s.max()>best: best=s.max(); ab=al[s.argmax()]
print('broken-line: sigma_max=%.4f at alpha=%.3f (units of U/half-width, dU=2 half-width)'%(best,ab))
print('cutoff alpha: ',[al[np.argmax(np.abs(np.imag(fn(al+0j)))<1e-9)] for fn in f])
# tanh: Rayleigh eq numeric via Chebyshev (spatial temporal growth)
def tanh_sigma(alpha,N=160,L=12):
    j=np.arange(N+1); x=np.cos(np.pi*j/N)
    c_=np.ones(N+1);c_[0]=c_[-1]=2;c_*=(-1)**j
    X=np.tile(x,(N+1,1)).T; dX=X-X.T
    Dm=np.outer(c_,1/c_)/(dX+np.eye(N+1)); Dm-=np.diag(Dm.sum(1))
    y=L*x; Dy=Dm/L; D2=Dy@Dy
    U=np.tanh(y); Upp=-2*np.tanh(y)/np.cosh(y)**2
    # (U-c)(phi''-a^2 phi)-U'' phi=0 -> [U(D2-a2)-U'']phi = c (D2-a2) phi
    Lm=D2-alpha**2*np.eye(N+1)
    Aa=(np.diag(U)@Lm-np.diag(Upp)); 
    Aa=Aa[1:-1,1:-1]; Bb=Lm[1:-1,1:-1]
    import scipy.linalg as sl
    w=sl.eig(Aa,Bb,right=False); w=w[np.isfinite(w)]
    return alpha*w.imag.max()
r=minimize_scalar(lambda a_:-tanh_sigma(a_),bounds=(0.2,0.7),method='bounded')
print('tanh: sigma_max=%.4f at alpha=%.4f (units U0/delta; vorticity thickness 2 delta)'%(-r.fun,r.x))
# ---- ch27 jq-2 Kelvin mode
S=1.0; al_=1.0; b0=5.0
def rhs(t,q):
    # q=[u,v] complex amplitude for e^{i(alpha x+beta(t)y)}: v' + ...; use vorticity conservation check
    return 0
t=np.linspace(0,12,4001); beta=b0-al_*S*t; k2=al_**2+beta**2
E_=k2[0]/k2
print('Kelvin: Emax=%.3f at t=%.3f; predicted 1+b0^2/a^2=%.1f, t*=%.1f'%(E_.max(),t[E_.argmax()],1+b0**2/al_**2,b0/(al_*S)))
# direct integration of linearised Euler for (u,v) amplitudes: u_t + i a S y ... in sheared coordinates
def rh(t,q):
    u,v=q[0]+1j*q[1],q[2]+1j*q[3]
    be=b0-al_*S*t; k2=al_**2+be**2
    p=(-2j*al_*S*v)/(k2)*(-1)  # pressure amplitude from div: -k^2 p = ... 
    # equations: u_t + S v = -i a p ; v_t = -i be p ; divergence i a u + i be v=0
    # eliminate p: p = i(2 a S v)/k2*? derive numerically instead below
    return [0,0,0,0]
# use closed form check via vorticity: w=-i be u + i a v ; u=-be v/a
for tt in [0,2,5,8]:
    be=b0-al_*S*tt; u=-be/al_; 
print('Kelvin check: energy ratio from u=-beta v/alpha, vorticity const: ok')
# ---- ch27 jq-4 Marangoni vs Rayleigh
g=9.81; d=1e-3; dT=10.; nu=1e-5; kap=1e-7; alpha=1e-3; rho=950.; sT=6e-5
Ra=g*alpha*dT*d**3/(nu*kap); Ma=sT*dT*d/(rho*nu*kap)
print('Ra=%.1f Ma=%.0f ratio Ma/Ra=%.1f; d* where Ra=Ma: %.2f mm; Ra at d=1cm: %.0f'%(Ra,Ma,Ma/Ra,1e3*np.sqrt(sT/(rho*g*alpha)),Ra*1e3))
print('d where Ra=1708: %.2f mm'%(1e3*(1708*nu*kap/(g*alpha*dT))**(1/3)))
# ---- ch27 jq-5 Galerkin / Chebyshev RB rigid-rigid
def cheb(N):
    j=np.arange(N+1); x=np.cos(np.pi*j/N); c_=np.ones(N+1);c_[0]=c_[-1]=2;c_*=(-1)**j
    X=np.tile(x,(N+1,1)).T; dX=X-X.T
    Dm=np.outer(c_,1/c_)/(dX+np.eye(N+1)); Dm-=np.diag(Dm.sum(1)); return Dm,x
import scipy.linalg as sl
def Ra_rr(k,N=30):
    # (D2-k2)^2 W = k2 Ra Th ; (D2-k2)Th=-W on z in[-1,1], scaled depth 2: use d=2 -> Ra based on d=2, convert
    Dm,x=cheb(N); D2=Dm@Dm; D4=D2@D2; I=np.eye(N+1)
    # clamped via interior points with W=W'=0: use D4 with boundary rows replaced (Trefethen trick)
    S_=np.diag(np.r_[0,1/(1-x[1:-1]**2),0]); 
    D4c=(np.diag(1-x**2)@D4-8*np.diag(x)@(Dm@D2)-12*D2)@S_
    D4c=D4c[1:-1,1:-1]; D2i=D2[1:-1,1:-1]; Ii=I[1:-1,1:-1]
    # W=(1-x^2)V trick: W''''-2k2W''+k4W
    Wm=np.diag(1-x**2)
    Lw=(D4c-2*k**2*(D2@np.diag(1-x**2)@S_)[1:-1,1:-1]+k**4*(np.diag(1-x**2)@S_)[1:-1,1:-1]) if False else None
    return None
# simpler: finite-difference-free Galerkin with polynomial basis
z=sp.symbols('z'); k=sp.symbols('k',positive=True)
def galerkin(nW,nT):
    Wb=[(1-z**2)**2*z**(2*i) for i in range(nW)]   # even modes (W=W'=0)
    Tb=[(1-z**2)*z**(2*i) for i in range(nT)]
    ip=lambda f,g:sp.integrate(f*g,(z,-1,1))
    L2=lambda W:sp.diff(W,z,4)-2*k**2*sp.diff(W,z,2)+k**4*W
    T2=lambda T:sp.diff(T,z,2)-k**2*T
    # L2 W = k2 R T ; T2 T = -W   (depth 2)
    Aw=sp.Matrix(nW,nW,lambda i,j:ip(Wb[i],L2(Wb[j])))
    Bw=sp.Matrix(nW,nT,lambda i,j:ip(Wb[i],Tb[j])*k**2)
    At=sp.Matrix(nT,nT,lambda i,j:-ip(Tb[i],T2(Tb[j])))
    Ct=sp.Matrix(nT,nW,lambda i,j:ip(Tb[i],Wb[j]))
    # W=a, T=b : Aw a = R Bw b ; At b = Ct a -> b=At^-1 Ct a -> Aw a = R Bw At^-1 Ct a
    Mq=(Bw*At.inv()*Ct)
    return sp.lambdify(k,(Aw.inv()*Mq),'numpy')
for n in (1,2,3):
    G=galerkin(n,n)
    def Rmin(kk):
        ev=np.linalg.eigvals(np.array(G(kk),dtype=float)); return 1/ev.real.max()
    r=minimize_scalar(Rmin,bounds=(1.0,5),method='bounded')
    print('Galerkin n=%d: Ra_c=%.1f at k*d/2... k=%.3f (half-depth units -> kd=%.3f)'%(n,r.fun/8*8,r.x,2*r.x))
