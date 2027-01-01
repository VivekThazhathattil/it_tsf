import numpy as np, sympy as sp
from scipy.integrate import quad, solve_ivp
r,R,n=sp.symbols('r R n',positive=True)
# Q1331 momentum correction
for nn in (7,):
    u=lambda x:(1-x)**(1/nn)
    Ub=quad(lambda x:u(x)*2*x,0,1)[0]; M=quad(lambda x:u(x)**2*2*x,0,1)[0]
    print('beta 1/7 power',M/Ub**2, 'Ubar/Umax',Ub)
print('beta laminar',quad(lambda x:(1-x*x)**2*2*x,0,1)[0]/quad(lambda x:(1-x*x)*2*x,0,1)[0]**2)
# Q1332 wake
U=10;a=0.3;b=0.05;rho=1.2
D=rho*quad(lambda y:U*(1-a*np.exp(-y*y/b**2))*U*a*np.exp(-y*y/b**2),-1,1)[0]
print('wake D',D, 'analytic',rho*U**2*a*b*np.sqrt(np.pi)*(1-a/np.sqrt(2)))
# Q1335 shock
g=1.4;M=2;r21=(g+1)*M**2/((g-1)*M**2+2);print('rho2/rho1',r21,'u2/u1',1/r21)
# Q1341 tank
AT=1.0;Ao=np.pi*0.01**2;Cd=0.6;h0=1.0;g=9.81
te=AT/(Cd*Ao)*np.sqrt(2*h0/g);print('t empty',te,te/60,'Ao/AT',Ao/AT)
s=solve_ivp(lambda t,h:-Cd*Ao/AT*np.sqrt(2*g*max(h[0],0)),[0,te],[h0],rtol=1e-10,atol=1e-12);print('numeric h(te)',s.y[0,-1])
th=AT/(Cd*Ao)*np.sqrt(2/g)*(np.sqrt(h0)-np.sqrt(0.5));print('t to half',th, 'half of volume time ratio',th/te)
# Q1342
x,z=sp.symbols('r z',positive=True);a_=sp.symbols('a')
ur=-a_*x/2;uz=a_*z;print('div',sp.simplify(sp.diff(x*ur,x)/x+sp.diff(uz,z)))
psi=sp.Function('psi')
# Q1348 elbow
d1=0.1;d2=0.05;Q=0.02;rho=1000;p1g=150e3
A1=np.pi*d1**2/4;A2=np.pi*d2**2/4;V1=Q/A1;V2=Q/A2
p2g=p1g+0.5*rho*(V1**2-V2**2);print('V1,V2,p2g',V1,V2,p2g)
# 90 deg elbow: x: p1A1+Rx=-mdot V1 ; y: -p2A2+Ry=mdot V2 (R = force of bend on fluid)
mdot=rho*Q
Rx=-mdot*V1-p1g*A1;Ry=mdot*V2+p2g*A2
print('A1,A2,mdot',A1,A2,mdot,'R on fluid',Rx,Ry,'force on bend',-Rx,-Ry,np.hypot(Rx,Ry))
# Q1351
X=sp.symbols('x');k=sp.symbols('k');uu=sp.sin(k*X);print(sp.simplify(uu*sp.diff(uu,X)-sp.sin(2*k*X)*k/2))
# Q1352 TG decay
nu=1e-6;k=2*np.pi/0.1;print('TG decay time energy 1/(2 nu k^2)',1/(2*nu*k**2))
# Q1343
kB=1.380649e-23;T=288.15;p=101325;d=3.7e-10;lam=kB*T/(np.sqrt(2)*np.pi*d**2*p);print('lambda',lam,'Kn 1um',lam/1e-6,'Kn 1cm',lam/1e-2)
# Q1354 sprinkler: two arms radius R=0.15, each nozzle d=4mm, total Q=0.2 L/s? speed
Rr=0.15;dn=0.004;Qn=2*np.pi*dn**2/4*3.0
print('sprinkler Vj=3, total Q',Qn)
# Q1355 pump
rho=1000;Q=0.05;r1=0.05;r2=0.15;Om=1500*2*np.pi/60;Vt1=0;Vt2=0.8*Om*r2
T=rho*Q*(r2*Vt2-r1*Vt1);print('Om',Om,'U2',Om*r2,'Vt2',Vt2,'T',T,'P',T*Om,'head',T*Om/(rho*Q*9.81))
