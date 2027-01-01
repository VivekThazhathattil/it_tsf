import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, solve_bvp
# P668
mu,Om,R,r=sp.symbols('mu Omega R r',positive=True)
ut=Om*R**2/r; tau=mu*r*sp.diff(ut/r,r); print('tau',sp.simplify(tau))
P=-2*sp.pi*R*(Om*R)*tau.subs(r,R); e=sp.diff(ut,r)/2-ut/r/2
D=sp.integrate(4*mu*e**2*2*sp.pi*r,(r,R,sp.oo)); print('P668',sp.simplify(P),sp.simplify(D))
# P670 mid-gap
def u(y,t,U=1,h=1,nu=1,N=400):
    n=np.arange(1,N+1); return U*(1-y/h)-2*U/np.pi*np.sum(np.exp(-n**2*np.pi**2*nu*t/h**2)/n*np.sin(n*np.pi*y/h))
for t in [0,0.005,0.02,0.05,0.1,0.3]: print('P670 t',t,[round(u(y,t),3) if t>0 else (1.0 if y==0 else 0.0) for y in [0.25,0.5,0.75]])
# P671 example
h1,h2,m1,m2=0.5,0.5,1.0,3.0; print('P671 ui/U',m2*h1/(m2*h1+m1*h2), 'tau',1/(h1/m1+h2/m2))
# P672 Hadamard-Rybczynski
a,U,A,B,C,Dd,m,mp=sp.symbols('a U A B C D m mp')
th=sp.symbols('theta')
r=sp.symbols('r',positive=True)
psi=(U*r**2/2+A*r+B/r)*sp.sin(th)**2; psip=(C*r**2+Dd*r**4)*sp.sin(th)**2
ur=lambda p:sp.diff(p,th)/(r**2*sp.sin(th)); ut=lambda p:-sp.diff(p,r)/(r*sp.sin(th))
tr=lambda p,mm:mm*(r*sp.diff(ut(p)/r,r)+sp.diff(ur(p),th)/r)
eqs=[sp.simplify(ur(psi).subs(r,a)),sp.simplify(ur(psip).subs(r,a)),sp.simplify((ut(psi)-ut(psip)).subs(r,a)),sp.simplify((tr(psi,m)-tr(psip,mp)).subs(r,a)/sp.sin(2*th)*1)]
eqs=[sp.simplify(e_/sp.sin(th)) if i>1 else sp.simplify(e_/sp.cos(th)) for i,e_ in enumerate(eqs)]
sol=sp.solve(eqs,[A,B,C,Dd],dict=True)[0]; print(sol)
Aa=sp.simplify(sol[A]); F=sp.simplify(-8*sp.pi*m*Aa); print('F',sp.factor(F))
print(sp.simplify(F-6*sp.pi*m*a*U*(2*m+3*mp)/(3*m+3*mp)))
print('limits',sp.limit(F,mp,sp.oo),sp.limit(F,mp,0))
print('B',sp.simplify(sol[B]),'D',sp.simplify(sol[Dd]))
# P673 cylinder
x,y=sp.symbols('x y'); rr,t=sp.symbols('rr t',positive=True); Bc=sp.symbols('Bc')
a1=sp.symbols('a1',positive=True)
f=Bc*(rr*sp.log(rr/a1)-rr/2+a1**2/(2*rr)); psi2=f*sp.sin(t)
lap=lambda g:sp.diff(g,rr,2)+sp.diff(g,rr)/rr+sp.diff(g,t,2)/rr**2
print('biharm',sp.simplify(lap(lap(psi2))))
print('BC',sp.simplify(f.subs(rr,a1)),sp.simplify(sp.diff(f,rr).subs(rr,a1)))
# force: u_r=psi_t/r, u_t=-psi_r ; p from grad p = mu lap u ; compute via vorticity: w=-lap psi ... use stress
ur2=sp.diff(psi2,t)/rr; ut2=-sp.diff(psi2,rr)
om=-lap(psi2)  # vorticity z-comp = -(lap psi) with this convention; mu*lap u = -mu curl(omega z)
# grad p = -mu curl(omega ez): p_r = -mu*(1/r) d om/dt , p_t = mu * r? use: (curl(w ez))_r=(1/r)dw/dt,(.)_t=-dw/dr
pr_=-mu*sp.diff(om,t)/rr; pt_=mu*sp.diff(om,rr)
p=sp.integrate(sp.simplify(pr_),rr); print('p check',sp.simplify(sp.diff(p,t)/rr-pt_))
p=sp.simplify(p)
srr=-p+2*mu*sp.diff(ur2,rr); srt=mu*(rr*sp.diff(ut2/rr,rr)+sp.diff(ur2,t)/rr)
fx=sp.integrate(sp.simplify(((srr*sp.cos(t)-srt*sp.sin(t))*rr).subs(rr,a1)),(t,0,2*sp.pi))/1
print('Fx per length',sp.simplify(fx))
# P674
print('torque',sp.integrate(-3*mu*Om*sp.sin(th)**3*2*sp.pi,(th,0,sp.pi)))
# P676,677,679,680
nu,rho,Uk,L,b=2.29e-6,800,0.5,10,4
for x_ in [5,10]:
    Rx=Uk*x_/nu; print('P676 x',x_,'Re',Rx,'delta cm',4.91*x_/np.sqrt(Rx)*100,'tau',0.332*rho*Uk**2/np.sqrt(Rx))
RL=Uk*L/nu; CD=1.328/np.sqrt(RL); print('ReL',RL,'CD',CD,'D one side',CD*0.5*rho*Uk**2*b*L)
# Blasius
from scipy.optimize import brentq
def shoot(s0,E=12):
    return solve_ivp(lambda e,Y:[Y[1],Y[2],-0.5*Y[0]*Y[2]],[0,E],[0,0,s0],rtol=1e-11,atol=1e-12,dense_output=True)
s0=brentq(lambda s:shoot(s).y[1,-1]-1,0.2,0.5); print('f\'\'(0)',s0); S=shoot(s0)
fb=lambda e:S.sol(e)
eta=brentq(lambda e:fb(e)[1]-0.456,0.5,3); f_,fp,fpp=fb(eta); print('eta',eta,'f',f_,'fpp',fpp)
Uu,nu2,x2=6,1.5e-5,0.15
sc=np.sqrt(nu2*x2/Uu); print('y mm',eta*sc*1e3,'v cm/s',0.5*np.sqrt(nu2*Uu/x2)*(eta*fp-f_)*100,'du/dy',Uu*fpp/sc, 'Rex',Uu*x2/nu2)
Re=1*30/1e-6; Cf=0.455/np.log10(Re)**2.58-1700/Re; print('P679 Re',Re,Cf,Cf*0.5*1000*1*30*17,'turb',0.074/Re**0.2*0.5e3*510)
Dp=np.sqrt(4*80/(np.pi*1.167*2.5*2.3)); V=np.sqrt(2*9.81*2.5); print('P680',Dp,V,V*Dp/1.5e-5)
# P681
e=sp.symbols('e'); X=sp.symbols('X')
for sg in [1,-1]:
    rt=((3+2*e)+sg*sp.sqrt(1+8*e+4*e**2))/2; print(sp.series(rt,e,0,3))
# P682
for eps in [0.1,0.01]:
    xs=np.linspace(0,1,2001)
    fun=lambda x,Y:np.vstack([Y[1],((2*x+1)*Y[1]-2*Y[0])/eps])
    bc=lambda ya,yb:np.array([ya[0]-1,yb[0]])
    s2=solve_bvp(fun,bc,xs,np.vstack([1-xs,-np.ones_like(xs)]),tol=1e-8,max_nodes=200000)
    comp=2*xs+1-3*np.exp(-3*(1-xs)/eps); print('P682',eps,np.max(abs(s2.sol(xs)[0]-comp)), s2.sol(0.5)[0],comp[1000])
