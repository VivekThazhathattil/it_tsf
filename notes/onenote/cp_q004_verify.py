import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.special import erfc
# Q37 Riccati transforms
x=sp.symbols('x'); P,Q,R=[sp.Function(n)(x) for n in 'PQR']; u=sp.Function('u')(x)
y=-u.diff(x)/(R*u)
res=sp.simplify((y.diff(x)-(P+Q*y+R*y**2))*R*u/ -1)
print('Q37 second-order form:', sp.simplify(sp.expand(res)))
# Q38
a,b,V0=0.6,0.3,0.01
f=lambda t,V:a*V-b*V**(4/3)
s=solve_ivp(f,[0,30],[V0],rtol=1e-11,atol=1e-14,dense_output=True)
ex=lambda t:(b/a+(V0**(-1/3)-b/a)*np.exp(-a*t/3))**-3
print('Q38 max err',max(abs(s.sol(t)[0]-ex(t)) for t in np.linspace(0,30,31)),'Vinf',(a/b)**3,ex(60))
# time to reach half V*: 
Vs=(a/b)**3; from scipy.optimize import brentq
print('t half',brentq(lambda t:ex(t)-Vs/2,0,60))
# Q42
X,Y=sp.symbols('X Y'); C=sp.symbols('C')
F=(X**2-Y**2)/X
print('Q42 check',sp.simplify(-sp.diff(F,X)/sp.diff(F,Y)-(X**2+Y**2)/(2*X*Y)))
# Q44
g=lambda x,y:(y-x)/(y+x)
x1=np.exp(np.pi/4)/np.sqrt(2); x0=-np.exp(-3*np.pi/4)/np.sqrt(2)
print('Q44 ends',x1,x0)
for xe in [x1-1e-4,x0+1e-4,0.0]:
  sol=solve_ivp(g,[1,xe],[0.0],rtol=1e-12,atol=1e-13)
  xx,yy=sol.t[-1],sol.y[0,-1]
  print(xe,yy,0.5*np.log(xx**2+yy**2)+np.arctan2(yy,xx) if xx>0 else np.log(np.hypot(xx,yy))+np.arctan2(yy,xx)-0, yy+xx)
print('y at x=0',np.exp(-np.pi/2))
# Q45
X,Y=sp.symbols('X Y',real=True)
Fh=sp.atan((Y-1)/(X-2))-sp.log(((X-2)**2+(Y-1)**2))/2
print('Q45',sp.simplify(sp.diff(Fh,X)+sp.diff(Fh,Y)*(X+Y-3)/(X-Y-1)))
# Q47
M=X**2*Y+Y**3;N=X**3+X*Y**2
print('Q47',sp.diff(M,Y),sp.diff(N,X),sp.simplify(sp.diff(M/(X**2+Y**2),Y)-sp.diff(N/(X**2+Y**2),X)))
# Q48 Blasius shooting and erfc
def rhs(t,z):return [z[1],z[2],-0.5*z[0]*z[2]]
fp=lambda s:solve_ivp(rhs,[0,10],[0,0,s],rtol=1e-11).y[1,-1]-1
print('f2(0)',brentq(fp,0.1,1))
eta=np.linspace(0,6,7);T=erfc(eta/2)
h=1e-5;Tpp=(erfc((eta+h)/2)-2*erfc(eta/2)+erfc((eta-h)/2))/h**2;Tp=(erfc((eta+h)/2)-erfc((eta-h)/2))/(2*h)
print('heat ODE resid',np.max(abs(Tpp+eta/2*Tp)))
print('pen',2*np.sqrt(1e-6*3600),'erfc(1)',erfc(1))
