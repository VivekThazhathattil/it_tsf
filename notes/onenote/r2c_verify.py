import numpy as np
from scipy import integrate, linalg
rng=np.random.default_rng(1)
print("== CH10")
# coflow
d,Uj,Ua=0.01,50.,2.
lm=np.sqrt(np.pi/4)*d*Uj/Ua; print("coflow l_m [m], /d",lm,lm/d)
# plume
g=9.81; Tj,Ta=400.,300.; gp=g*(1-Ta/Tj); d=0.02;U=5.;Q=np.pi/4*d*d*U
M=Q*U*(Ta/Tj); B=gp*Q   # M per ambient density, rho_j/rho_a=Ta/Tj
for M_ in (Q*U, M):
    lM=M_**0.75/B**0.5; print("plume g'",gp,"Q",Q,"M",M_,"B",B,"lM",lM,"lM/d",lM/d)
# wake drag
U0,Dc,sig,a=10.,0.01,0.015,0.18
th=sig*np.sqrt(2*np.pi)*(a-a*a/np.sqrt(2)); print("theta mm",th*1e3,"CD",2*th/Dc,"lin",2*a*sig*np.sqrt(2*np.pi)/Dc)
f=lambda y:(1-a*np.exp(-y*y/2/sig**2))*a*np.exp(-y*y/2/sig**2)
print("num theta",integrate.quad(f,-1,1)[0]*1e3)
# jet averaging
x=np.linspace(0,40,400001); Uc=np.minimum(1,6.2/np.maximum(x,1e-9)*1.0)  # in Uj, x in d
Uc=np.minimum(1.0,6.2/np.maximum(x,1e-9)); T=integrate.trapezoid(1/Uc,x); print("flush time d/Uj",T)
for xx in (20,30,40):
    dh=0.094*xx; Ucx=6.2/xx; TI=dh/Ucx; print(xx,"half-width",dh,"Uc",Ucx,"TI",TI,
     "T for 3% var",4*TI/0.03**2,"T for 3% mean(rel to sigma)",2*TI/0.03**2)
# cov MC
rho=-0.45
for N in (1000,15000):
    est=[]
    for _ in range(2000):
        z=rng.standard_normal((N,2)); u=z[:,0]; v=rho*z[:,0]+np.sqrt(1-rho**2)*z[:,1]
        est.append(np.mean(u*v))
    est=np.array(est); print("N",N,"rel std",est.std()/abs(rho),"theory",np.sqrt((1+rho**2)/N)/abs(rho))
print("N for 2%",(1+rho**2)/(0.02*rho)**2)
a_=np.sqrt(2)-1
for xm in (1,2,3,4): print("mom fraction r<",xm,"r1/2",1-(1+a_*xm*xm)**-3)
print("== CH11")
# Reichardt
kap=0.41
U=lambda y:np.log(1+kap*y)/kap+7.8*(1-np.exp(-y/11)-y/11*np.exp(-y/3))
for y1 in (0.2,0.5,1,2,5):
    one=U(y1)/y1
    y2=2*y1; # 2nd-order one-sided with U(0)=0 on nonuniform: dU/dy|0 = (y2^2 U1 - y1^2 U2)/(y1 y2 (y2-y1))
    two=(y2**2*U(y1)-y1**2*U(y2))/(y1*y2*(y2-y1))
    print("y1+",y1,"1st",one,"2nd",two)
for u_,nu,name in ((0.4,1.5e-5,"tunnel"),(0.5,1e-6,"water"),(8.75,3.8e-5/1000*1000/1000*1,"x")):
    pass
for name,ut,nu in (("air tunnel 10m/s",0.4,1.5e-5),("water channel",0.02,1e-6),("airliner cruise",8.75,3.8e-5)):
    print(name,"nu/ut um",nu/ut*1e6,"streak spacing mm",100*nu/ut*1e3)
# averaging
Lxp,Lzp=2262.,1131.; Np=Lxp*Lzp/(500*100); print("independent patches",Np)
for Ti in (30,):
    T=0.4**2*2*Ti/(Np*(0.005)**2); print("T+",T,"T u_tau/delta",T/180)
# vD
gam=1.4;r=0.89
for Mm in (2,5,8):
    c=r*(gam-1)/2*Mm**2; Taw=1+c; b=c/Taw; print("M",Mm,"Taw/Te",Taw,"UvD/Ue",np.arcsin(np.sqrt(b))/np.sqrt(b))
for Reth in (1000,2000,4000,8000): print(Reth,1.13*Reth**0.843)
print("Re_th for Re_tau 2000",(2000/1.13)**(1/0.843))
print("== CH12")
# KL
Sij=np.diag([1.,-1.,0.]); Om=np.zeros((3,3)); 
print("stag SS",2*np.sum(Sij*Sij),"Omega^2",np.sum(Om*Om))
g_=np.zeros((3,3)); g_[0,1]=1; S=(g_+g_.T)/2; O=(g_-g_.T)/2
print("shear 2SS",2*np.sum(S*S),"S*Om",np.sqrt(2*np.sum(S*S))*np.sqrt(2*np.sum(O*O)))
Cm,C1,C2=0.09,1.44,1.92
def rhs(t,y,a,KL=False):
    k,e=y; nt=Cm*k*k/e; P=4*nt*a*a
    if KL: P=0.
    return [P-e, C1*e/k*P-C2*e*e/k]
for KL in (False,True):
    sol=integrate.solve_ivp(rhs,[0,10],[1,1],args=(1.,KL),rtol=1e-9,dense_output=True)
    print("KL" if KL else "std","k(10)",sol.y[0,-1],"k(5)",sol.sol(5)[0])
print("fixed aT",np.sqrt((C2-1)/(C1-1)/(4*Cm)),"growth rate/a",( (C2-1)/(C1-1)-1)/np.sqrt((C2-1)/(C1-1)/(4*Cm)))
# buoyancy
for N2,S,Prt in ((1e-4,0.01,0.9),(1e-4,0.02,0.9),(1e-4,0.005,0.9)):
    Ri=N2/S**2; print("N2",N2,"S",S,"Ri",Ri,"Rif",Ri/Prt)
# under-relax
for G in (-3.,):
    for al in (0.3,0.49,0.51,0.7):
        x=1.0; xs=0.0
        for n in range(200): x=(1-al)*x+al*(G*x)
        print("G'",G,"alpha",al,"|x| after 200",abs(x), "rate",abs(1-al*(1-G)))
# barycentric
def bary(R):
    k=np.trace(R)/2; b=R/(2*k)-np.eye(3)/3; l=np.sort(np.linalg.eigvalsh(b))[::-1]
    C1c=l[0]-l[1]; C2c=2*(l[1]-l[2]); C3c=3*l[2]+1
    return k,l,(C1c,C2c,C3c)
Rm=np.array([[1.0,-0.3,0],[-0.3,0.4,0],[0,0,0.6]]) # k=1; b12=-0.15
print("measured",bary(Rm))
Rb=np.array([[2/3,-0.3,0],[-0.3,2/3,0],[0,0,2/3]])
print("boussinesq shear",bary(Rb))
print("isotropic",bary(np.eye(3)*2/3))
print("realiz limit Cmu: S T bound simple shear",2/(3*0.09),"max strain",1/(3*0.09))
print("== CH13")
C2s=2.0; print("S3/S2^1.5",-0.8/C2s**1.5)
p=np.arange(1,9); zsl=p/9+2*(1-(2/3)**(p/3)); print("SL",dict(zip(p,zsl.round(3))))
print("flat exponent",zsl[3]-2*zsl[1], "ratio over 1000",1000**(-(zsl[3]-2*zsl[1])), "E exponent",1+zsl[1],"factor over decade",10**(1+zsl[1]-5/3))
# modified wavenumber
kh=np.linspace(1e-4,np.pi,300001)
def kt(o):
    if o==2: return np.sin(kh)
    if o==4: return 4/3*np.sin(kh)-np.sin(2*kh)/6
    if o==6: return 3/2*np.sin(kh)-3/10*np.sin(2*kh)+np.sin(3*kh)/30
    if o=='c6': return (28/9*np.sin(kh)+1/9*np.sin(2*kh)/ 1.0*0)  # placeholder
for o in (2,4,6):
    err=np.abs(kt(o)/kh-1); i=np.argmax(err>0.01); khtol=kh[i]; print("order",o,"kh at 1% err",khtol,"ratio pts/dim vs spectral",(2*np.pi/3)/khtol,"3D",((2*np.pi/3)/khtol)**3)
# compact 6th (alpha=1/3,a=14/9,b=1/9): k~=(a sin kh + b/2 sin 2kh)/(1+2alpha cos kh)
kc=(14/9*np.sin(kh)+1/9/2*np.sin(2*kh))/(1+2/3*np.cos(kh)); err=np.abs(kc/kh-1); i=np.argmax(err>0.01); print("compact6 kh",kh[i],(2*np.pi/3)/kh[i])
# kurtosis
def flat(x): return np.mean(x**4)/np.mean(x**2)**2
for N in (1000,10000,100000):
    g=[flat(rng.standard_normal(N)) for _ in range(1000)]
    s2=1.2
    m=[flat(rng.standard_normal(N)*np.sqrt(np.exp(np.sqrt(s2)*rng.standard_normal(N)))) for _ in range(1000)]
    print("N",N,"Gauss F",np.mean(g),"rel std",np.std(g)/np.mean(g),"theory",np.sqrt(24/N)/3,"| mixture F",np.mean(m),"rel std",np.std(m)/np.mean(m), "th F",3*np.exp(s2))
# projection
n=16; k1=np.fft.fftfreq(n,1/n); KX,KY,KZ=np.meshgrid(k1,k1,k1,indexing='ij'); K=np.array([KX,KY,KZ]); K2=(K**2).sum(0); K2[0,0,0]=1
uh=np.fft.fftn(rng.standard_normal((3,n,n,n)),axes=(1,2,3))
P=lambda v: v-K*((K*v).sum(0))/K2
v=P(uh); print("div after",np.abs((K*v).sum(0)).max(),"idemp",np.abs(P(v)-v).max())
# RK4
z=lambda s: 1+s+s**2/2+s**3/6+s**4/24
x=np.linspace(0,4,400001); print("RK4 real",x[np.argmax(np.abs(z(-x))>1)],"imag",x[np.argmax(np.abs(z(1j*x))>1)])
eta=1.5**-1*1; kmax=256/3; eta=1.5/kmax; nu=eta**(4/3); print("eta",eta,"nu",nu,"tau_eta",np.sqrt(nu),"kmax",kmax)
dtc=2.828/(kmax*8); dtv=2.785/(nu*3*kmax**2); print("dt_conv",dtc,dtc/np.sqrt(nu),"dt_visc",dtv,dtv/np.sqrt(nu))
# linear forcing
A=0.5; L=1.0; c=1.0  # eps = c k^{3/2}/L? use dk/dt=2A k - c k^1.5
sol=integrate.solve_ivp(lambda t,k:[2*A*k[0]-c*k[0]**1.5],[0,50],[0.01],rtol=1e-10); print("k_inf",sol.y[0,-1],"theory",(2*A/c)**2)
# 4/5 law check sympy
import sympy as sp
r,e=sp.symbols('r e',positive=True); S3=sp.Function('S3')
print(sp.simplify(sp.diff(r**4*(-sp.Rational(4,5)*e*r),r)/(3*r**4)))
print("== CH14")
# Germano
n=256; u=rng.standard_normal((2,n)); 
def filt(f): return 0.25*np.roll(f,1,-1)+0.5*f+0.25*np.roll(f,-1,-1)
ub=filt(u); uu=filt(np.array([u[0]*u[0],u[0]*u[1],u[1]*u[1]]))
tau=uu-np.array([ub[0]*ub[0],ub[0]*ub[1],ub[1]*ub[1]])
ubh=filt(ub); T=filt(uu)-np.array([ubh[0]*ubh[0],ubh[0]*ubh[1],ubh[1]*ubh[1]])
L=filt(np.array([ub[0]*ub[0],ub[0]*ub[1],ub[1]*ub[1]]))-np.array([ubh[0]*ubh[0],ubh[0]*ubh[1],ubh[1]*ubh[1]])
print("germano resid",np.abs(L-(T-filt(tau))).max())
# model table
def models(g):
    S=(g+g.T)/2; O=(g-g.T)/2; Sn=np.sqrt(2*np.sum(S*S))
    g2=g@g; Sd=(g2+g2.T)/2-np.trace(g2)/3*np.eye(3)
    SS=np.sum(S*S); SdSd=np.sum(Sd*Sd)
    wale=SdSd**1.5/(SS**2.5+SdSd**1.25) if SS+SdSd>0 else 0
    al=g; be=al.T@al
    B=be[0,0]*be[1,1]-be[0,1]**2+be[0,0]*be[2,2]-be[0,2]**2+be[1,1]*be[2,2]-be[1,2]**2
    vre=np.sqrt(max(B,0)/np.sum(al*al)) if np.sum(al*al)>0 else 0
    return Sn,wale,vre
flows={"simple shear":[[0,1,0],[0,0,0],[0,0,0]],"solid-body rot":[[0,-1,0],[1,0,0],[0,0,0]],"plane strain":[[1,0,0],[0,-1,0],[0,0,0]],"axisym strain":[[1,0,0],[0,-.5,0],[0,0,-.5]],"2D rot+strain":[[1,1,0],[-1,-1,0],[0,0,0]],"isotropic ex":[[1,0,0],[0,1,0],[0,0,-2]]}
for k,gm in flows.items(): print(k,[round(float(x),4) for x in models(np.array(gm,float))])
# sharp filter undershoot
N=1024;x=np.arange(N)/N*2*np.pi; c=(np.abs(x-np.pi)<0.5).astype(float)
ch=np.fft.fft(c); kk=np.fft.fftfreq(N,1/N)
for kc in (8,32): 
    f=np.fft.ifft(ch*(np.abs(kk)<=kc)).real; print("sharp kc",kc,"min",f.min(),"max",f.max())
    for name,G in (("box",lambda k:np.sinc(k*(2*np.pi/ (2*kc))/np.pi)),("gauss",lambda k:np.exp(-(k*(2*np.pi/(2*kc)))**2/24))):
        f=np.fft.ifft(ch*G(kk)).real; print(name,f.min(),f.max())
print("== CH15")
n=16; ex=(-1.0)**np.arange(n); D0=lambda f:(np.roll(f,-1)-np.roll(f,1))/2
print("D0 chk",np.abs(D0(ex)).max(),"wide lap",np.abs(D0(D0(ex))).max(),"compact lap",(np.roll(ex,-1)-2*ex+np.roll(ex,1))[0]/ex[0])
# chebyshev
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
Retau=180.
for N in (64,128):
    D,x=cheb(N); D2=(D@D)[1:-1,1:-1]; lam=np.abs(np.linalg.eigvals(D2)).max(); nu=1/Retau
    dyw=(1-x[1])*Retau; dtv=2.51/(nu*lam)
    print("N",N,"dy1+",dyw,"lam max",lam,"dt+ visc (RK3 2.51)",dtv*1/ (1/Retau)*0+dtv*1*1/ (1/ Retau) if False else dtv*Retau)  # dt in delta/u_tau -> +units: dt*u_tau^2/nu=dt*Retau
Retau=180.
for N in (64,128):
    D,x=cheb(N); D2=(D@D)[1:-1,1:-1]; lam=np.abs(np.linalg.eigvals(D2)).max(); nu=1/Retau
    dt=2.51/(nu*lam); print("N",N,"dt (delta/u_tau)",dt,"dt+",dt*Retau,"conv dt+ for dx+=10,u+=20 CFL1",10/20)
# 3rd order upwind
for khh in (np.pi/8,np.pi/4,np.pi/2,np.pi):
    re=(1-np.cos(khh))**2/3; print("kh",khh,"upwind damp coeff (x |u|/h)",re," SGS (Cs=.17,Delta=h,Sh/u)",0.0289*khh**2)
# poisson solvability
n=8; L1=(np.diag(-2*np.ones(n))+np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1)); L1[0,0]=-1;L1[-1,-1]=-1
Lp=np.kron(L1,np.eye(n))+np.kron(np.eye(n),L1); b=rng.standard_normal(n*n); b0=b-b.mean()
for name,bb in (("consistent",b0),("inconsistent",b0+0.1)):
    sol=np.linalg.lstsq(Lp,bb,rcond=None); r=Lp@sol[0]-bb; print(name,"residual",np.linalg.norm(r),"expected",0.1*np.sqrt(n*n) if name=="inconsistent" else 0)
# Coles-Fernholz
for Reth in (1000,2000,4000,8000): print(Reth,"Cf",2/((1/0.384)*np.log(Reth)+4.127)**2)
# Lorenz
def lor(t,s): return [10*(s[1]-s[0]),s[0]*(28-s[2])-s[1],s[0]*s[1]-8/3*s[2]]
s0=[1.,1.,1.]; a=integrate.solve_ivp(lor,[0,40],s0,rtol=1e-13,atol=1e-14,dense_output=True)
a0=integrate.solve_ivp(lor,[0,60],s0,rtol=1e-13,atol=1e-14,dense_output=True); s1=a0.sol(10) # on attractor
A=integrate.solve_ivp(lor,[0,60],s1,rtol=1e-13,atol=1e-14,dense_output=True,method='DOP853'); B=integrate.solve_ivp(lor,[0,60],s1+np.array([1e-12,0,0]),rtol=1e-13,atol=1e-14,dense_output=True,method='DOP853')
t=np.linspace(0,60,6001); sep=np.linalg.norm(A.sol(t)-B.sol(t),axis=0)
print("lorenz sep 1e-12 -> O(1) time",t[np.argmax(sep>1)],"lambda est",np.log(1/1e-12)/t[np.argmax(sep>1)] ,"ln(1e15)/0.9",np.log(1e15)/0.9)
