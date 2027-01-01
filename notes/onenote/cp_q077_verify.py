import numpy as np, sympy as sp
from scipy.linalg import expm
from scipy.integrate import solve_ivp
# --- Q1544 Lamb-Oseen
r,t,nu,G,R=sp.symbols('r t nu Gamma R',positive=True)
w=G/(4*sp.pi*nu*t)*sp.exp(-r**2/(4*nu*t))
print('LO diffusion residual',sp.simplify(sp.diff(w,t)-nu*(sp.diff(w,r,2)+sp.diff(w,r)/r)))
Ge=G*(1-sp.exp(-R**2/(4*nu*t)))
print('dGamma/dt - 2 pi R nu w_r',sp.simplify(sp.diff(Ge,t)-2*sp.pi*R*nu*sp.diff(w,r).subs(r,R)))
for tt in (10,25,100,400): print('t',tt,'Gamma_enc/Gamma',1-np.exp(-(0.01**2)/(4e-6*tt)))
# wall vorticity flux check, Poiseuille
y,Gp,mu,h=sp.symbols('y G mu h',positive=True); u=Gp*y*(h-y)/(2*mu); om=-sp.diff(u,y)
print('nu*om_y at wall', sp.simplify(sp.diff(om,y).subs(y,0)*mu), '(times 1/rho => G/rho)')
# --- Q1547 identity curl(grad p/rho)=grad(1/rho) x grad p
x1,x2,x3=sp.symbols('x1 x2 x3'); X=[x1,x2,x3]
rho=sp.Function('rho')(*X); p=sp.Function('p')(*X)
f=[sp.diff(p,a)/rho for a in X]
curl=lambda v:[sp.diff(v[2],x2)-sp.diff(v[1],x3),sp.diff(v[0],x3)-sp.diff(v[2],x1),sp.diff(v[1],x1)-sp.diff(v[0],x2)]
c1=curl(f); g=[sp.diff(1/rho,a) for a in X]; gp=[sp.diff(p,a) for a in X]
c2=[g[1]*gp[2]-g[2]*gp[1],g[2]*gp[0]-g[0]*gp[2],g[0]*gp[1]-g[1]*gp[0]]
print('curl identity',[sp.simplify(a-b) for a,b in zip(c1,c2)])
# --- Q1551 cylindrical components (axisymmetric, generic fields)
x,yy,z,tt_=sp.symbols('x y z t',real=True); rr=sp.sqrt(x**2+yy**2)
ur=sp.Function('ur')(rr,z,tt_);ut=sp.Function('ut')(rr,z,tt_);uz=sp.Function('uz')(rr,z,tt_)
U=[ur*x/rr-ut*yy/rr, ur*yy/rr+ut*x/rr, uz]; V=[x,yy,z]
W=curl_=[sp.diff(U[2],yy)-sp.diff(U[1],z),sp.diff(U[0],z)-sp.diff(U[2],x),sp.diff(U[1],x)-sp.diff(U[0],yy)]
adv=lambda F:[sum(U[k]*sp.diff(F[i],V[k]) for k in range(3))+sp.diff(F[i],tt_) for i in range(3)]
str_=lambda:[sum(W[k]*sp.diff(U[i],V[k]) for k in range(3)) for i in range(3)]
lap=lambda F:[sum(sp.diff(F[i],a,2) for a in V) for i in range(3)]
D=adv(W); S=str_(); L=lap(W)
# components at y=0 (x=r): e_r=x, e_theta=y, e_z=z ; define scalar fields wr,wt,wz as functions of (r,z)
rs=sp.symbols('rs',positive=True)
def at0(e): return e.subs(yy,0).doit().subs(x,rs)
Wr,Wt,Wz=[at0(c) for c in W]
print('omega comps', sp.simplify(Wr), '|', sp.simplify(Wt), '|', sp.simplify(Wz))
# claimed: omega_r=-d_z ut, omega_t=d_z ur - d_r uz, omega_z=(1/r)d_r(r ut)
rv=sp.Symbol('rv',positive=True)
UR=sp.Function('ur')(rv,z,tt_);UT=sp.Function('ut')(rv,z,tt_);UZ=sp.Function('uz')(rv,z,tt_)
wr=-sp.diff(UT,z); wt=sp.diff(UR,z)-sp.diff(UZ,rv); wz=sp.diff(rv*UT,rv)/rv
Dm=lambda f: sp.diff(f,tt_)+UR*sp.diff(f,rv)+UZ*sp.diff(f,z)
lp=lambda f: sp.diff(f,rv,2)+sp.diff(f,rv)/rv+sp.diff(f,z,2)
claims=[ # theta: D w_t = w_r(d_r ut - ut/r)+w_z d_z ut + w_t ur/r  ; viscous lap(w_t)-w_t/r^2
 ('r', wr*sp.diff(UR,rv)+wz*sp.diff(UR,z), lp(wr)-wr/rv**2, Dm(wr)),
 ('t', wr*(sp.diff(UT,rv)-UT/rv)+wz*sp.diff(UT,z)+wt*UR/rv, lp(wt)-wt/rv**2, Dm(wt)),
 ('z', wr*sp.diff(UZ,rv)+wz*sp.diff(UZ,z), lp(wz), Dm(wz))]
# vector-component conversions of cartesian D, S, L at y=0
cart=[(D,0),(S,0),(L,0)]
def comp(vec,i): return sp.simplify(at0(vec[i]).subs(rs,rv))
for i,(nm,st,vi,dm) in enumerate(claims):
    # cartesian index: r->0, t->1, z->2
    Dc,Sc,Lc=[comp(v,i) for v in (D,S,L)]
    # D_cart_theta = Dm(w_t)+ut*w_r/r ; D_cart_r = Dm(w_r) - ut*w_t/r
    extra={0:-UT*wt/rv,1:UT*wr/rv,2:0}[i]
    res=sp.simplify(Dc-(dm+extra)); res2=sp.simplify(Sc-({0:st+ -wt*UT/rv + wt*UT/rv,1:st+UT*wr/rv,2:st}[i]) )
    print(nm,'D-conv',sp.simplify(res.doit()),' lap vs claim',sp.simplify((Lc-vi).doit()))
    # full claimed balance: Dm(w) = st + nu*vi, using (Dc = Sc + nu Lc) identity check not needed (kinematic)
    print(nm,'stretch cart vs claimed', sp.simplify((Sc-({0:st-wt*UT/rv,1:st+wt*0+(-UT*wr/rv+UT*wr/rv),2:st}[i])).doit()))
print('---- part 2')
# Q1552: flux of omega through material surface in linear flow u=Ax
al=2.0; A=np.array([[-al/2,-0.3,0],[0.3,-al/2,0],[0,0,al]])  # strain + rotation; div u = 0
# vorticity of u=Ax: omega_i = eps_ijk A_kj
om=lambda A:np.array([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
print('omega0',om(A))   # linear flow: omega constant in space but evolves via Dw/Dt=A w? (check below)
# material element: S(t)=det(F) F^{-T} S0 ; omega(t) from Dw/Dt=(w.grad)u=A w (Euler w/ pressure Hessian ignored: linear flow check of identity only)
S0=np.array([0,0,1.0]); w0=np.array([0,0,1.0])
for tt in (0,0.5,1.0):
    F=expm(A*tt); S=np.linalg.det(F)*np.linalg.inv(F).T@S0; w=F@w0
    print(tt,'flux w.S',w@S,'|w|',np.linalg.norm(w))
# compressible: A=diag(0,0,-b): omega_z const, tube shortens; rho ~ 1/det F
b=1.0
for tt in (0,0.5,1.0):
    F=expm(np.diag([0,0,-b])*tt); S=np.linalg.det(F)*np.linalg.inv(F).T@S0; w=F@w0
    rho=1/np.linalg.det(F); print('compr',tt,'w',w[2],'rho',rho,'w/rho',w[2]/rho,'flux',w@S)
# Q1553: model D|w|/Dt = kappa|w|^2
kap,w0_=0.1,10.0; T=1/(kap*w0_)
sol=solve_ivp(lambda t,y:[kap*y[0]**2,y[0]],[0,0.999*T],[w0_,0],rtol=1e-11,atol=1e-12,dense_output=True)
for fr in (0.5,0.9,0.99,0.999):
    tt=fr*T; print('t/T',fr,'num',sol.sol(tt)[0] if tt<=0.999*T else None,'exact',w0_/(1-kap*w0_*tt),'int|w|',sol.sol(tt)[1],'exact',-np.log(1-kap*w0_*tt)/kap)
# Q1551 numbers
G,Rr,a=0.01,0.03,0.003
print('ring U',G/(4*np.pi*Rr)*(np.log(8*Rr/a)-0.25),'ln8R/a',np.log(8*Rr/a))
Gt=0.01*np.pi*1000**2; print('tornado Gamma',Gt,'u0',Gt/(2*np.pi*1000),'w at a=100',Gt/(np.pi*100**2),'u at 100',Gt/(2*np.pi*100))
# ring R doubling, tube volume fixed: a^2 R const
print('ring R x2: a ratio',(0.5)**0.5,'w ratio',2.0)
# Q1563
mu_he=6.62607015e-34/(4.002602*1.66053906660e-27); print('kappa He4',mu_he)
Gam=0.05; a_=0.01; m=1000*np.pi*a_**2*1.0; print('L tube per m',m*Gam/(4*np.pi), 'I*Omega',0.5*m*a_**2*(Gam/(np.pi*a_**2)/2))
print('KE ratio r/2',(1/0.5)**2,'u ratio',2)
# Q1550
Re=1e5; print('L/eta',Re**0.75,'N3',Re**2.25)
for t_ in (1e4/1.5e-5,): print('tornado laminar diffusion time s',t_,'years',t_/3.15e7,'turnover',100/50)
print('tip vortex rc=0.05',0.05**2/1.5e-5)
