import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
# P651
m,a,U=2.0,1.0,1.0
h=brentq(lambda h:h-a/np.tan(np.pi*U*h/m),1e-3,m/(2*U)-1e-9); print('P651 h',h)
psi=lambda x,y:U*y+m/(2*np.pi)*(np.arctan2(y,x+a)-np.arctan2(y,x-a))
print(' psi(0,h)',psi(0,h),' xs',a*np.sqrt(1+m/(np.pi*a*U)),' u(xs)',U-m*a/(np.pi*(a*a*(1+m/(np.pi*a*U))-a*a)))
# P652
G,a,U=3.0,1.0,1.0
ps=lambda x:G**2*a**2/(2*np.pi**2*(x*x+a*a)**2)-U*G*a/(np.pi*(x*x+a*a))
print('P652 F',2*quad(ps,0,np.inf)[0],G**2/(4*np.pi*a)-U*G)
# P655
F=quad(lambda t:(1-2.25*np.sin(t)**2)*np.sin(t)**2,0,np.pi)[0]
print('P655 lift/(rho U^2 a^2)',-F,11*np.pi/32,' coeff',(-F)*3/(2*np.pi),33/64)
# P657
K=1.0
xr=brentq(lambda x:x*x*(x-1)-K,1,5); xf=brentq(lambda X:X*X*(X+1)-K,0,5); print('P657',xr,xf,xr+xf)
Q,a=4*np.pi*K,1.0;U=1.0
R0=lambda x,r:np.hypot(x,r);Ra=lambda x,r:np.hypot(x-a,r)
psi2=lambda x,r:.5*U*r*r-Q/(4*np.pi)*x/R0(x,r)+Q/(4*np.pi*a)*(R0(x,r)-Ra(x,r))
for x in [-xf,xr,0.5]: print(' psi at axis',x,psi2(x,1e-9))
for x in [-0.5,0,0.5,1,1.4]:
    r=brentq(lambda r:psi2(x,r),1e-6,5); print(' body radius at x',x,r)
# P658
k=np.pi*U*a;rinf=np.sqrt(k*a/(np.pi*U))
ps3=lambda x,r:.5*U*r*r+k/(4*np.pi)*(Ra(x,r)-R0(x,r))
Xs=(-1+np.sqrt(2))/2;print('P658 rinf',rinf,'Xs',Xs, 'point-source',np.sqrt(k*a/(4*np.pi*U)))
Qp=k*a
ps4=lambda x,r:.5*U*r*r-Qp/(4*np.pi)*x/R0(x,r)
for x in [-0.2,-0.1,0,0.5,1,2,5,20,100]:
    r1=brentq(lambda r:ps3(x,r)-k*a/(4*np.pi),1e-9,5) if x>-Xs else np.nan
    try: r2=brentq(lambda r:ps4(x,r)-Qp/(4*np.pi),1e-9,5)
    except: r2=np.nan
    print(' x',x,'line',r1,'point',r2)
# P660
print('P660',5/3*1.23*1600*3)
# P663 dimension matrix rank
M=np.array([[0,1,0,0,-3,-1,1],[1,1,-1,1,0,-1,0]]);
D=np.array([[1,0,0,0,1,1,1],[2,1,0,1,-3,-1,-1]]) # unused
import sympy as sp
# vars P,d,U,w,c,rho,mu ; rows M,L,T
A=sp.Matrix([[1,0,0,0,0,1,1],[2,1,1,0,1,-3,-1],[-3,0,-1,-1,-1,0,-1]])
print('P663 rank',A.rank(),'null',[list(v) for v in A.nullspace()])
# P664
R=287.05;T=300;p=2e5;rho=p/(R*T);mu=1.458e-6*T**1.5/(T+110.4);nu=mu/rho
nuw=1.0e-6;Up=30/3.6;Um=Up*nu/nuw*25
print('P664 rho',rho,'mu',mu,'nu',nu,'Um',Um,'Ma',Um/np.sqrt(1.4*R*T),'Fratio',rho*Um**2/(1000*Up**2*625),rho*nu**2/(1000*nuw**2))
# P661 / 662
print('P661',quad(lambda x:x*x/(x*x+1)**2,-np.inf,np.inf)[0],np.pi/2)
