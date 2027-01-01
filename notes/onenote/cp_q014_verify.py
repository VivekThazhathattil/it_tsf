import sympy as sp, numpy as np
from scipy.special import erf
A,B,C,th=sp.symbols('A B C theta',real=True)
c,s=sp.cos(th),sp.sin(th)
A1=A*c**2+B*s*c+C*s**2; B1=2*(C-A)*s*c+B*(c**2-s**2); C1=A*s**2-B*s*c+C*c**2
print('Q221 disc invariant',sp.simplify(B1**2-4*A1*C1-(B**2-4*A*C)))
print('Q221 A\'+C\'',sp.simplify(A1+C1-A-C))
print('Q221 B\' form',sp.simplify(B1-((C-A)*sp.sin(2*th)+B*sp.cos(2*th))))
# angle removing B'
print('Q221 tan2theta',sp.simplify(B1.subs(th,sp.atan(B/(A-C))/2)))
# Q226 wave
x,t,cc=sp.symbols('x t c',positive=True)
xi,eta=sp.symbols('xi eta'); F=sp.Function('F'); G=sp.Function('G')
u=F(x-cc*t)+G(x+cc*t); print('Q226 wave',sp.simplify(sp.diff(u,t,2)-cc**2*sp.diff(u,x,2)))
f=sp.Function('f'); w=f(x-cc*t,x+cc*t)
# Q226 xi=x-ct,eta=x+ct; u_tt - c^2 u_xx = -4c^2 u_xi_eta; test with u=xi*eta
uu=(x-cc*t)*(x+cc*t); print('Q226 test',sp.simplify(sp.diff(uu,t,2)-cc**2*sp.diff(uu,x,2)),'expected',-4*cc**2)
# Q230 Tricomi characteristic
X=sp.symbols('X',negative=True)
print('Q230 char',sp.simplify(sp.diff(sp.Rational(2,3)*(-X)**sp.Rational(3,2),X)**2+X))
# Airy solution of Tricomi: u=Ai(-x)cos(ky)... check separable: y''=-k^2 -> X''+ k^2 x X=0 => X=Ai(-k^(2/3)x)
from scipy.special import airy
print('Airy zero crossings sample', airy(-3.0)[0])
# transonic disc
px,py,c2=sp.symbols('px py c2')
print('Q230 transonic',sp.factor(sp.expand((2*px*py)**2-4*(c2-px**2)*(c2-py**2))))
# Q227 Hadamard: u=sin(nx)e^{ny}/n
n=sp.symbols('n',positive=True); y=sp.symbols('y',positive=True)
uh=sp.sin(n*x)*sp.exp(n*y)/n; print('Q227 Hadamard lap',sp.simplify(sp.diff(uh,x,2)+sp.diff(uh,y,2)))
for nn,yy in [(10,1),(50,1)]: print(' n,y',nn,yy,'data size 1/n=',1/nn,'sol amp',np.exp(nn*yy)/nn)
# Q228 Heaviside erf
uex=(1+sp.erf(x/(2*sp.sqrt(sp.symbols('a',positive=True)*t))))/2
a=sp.symbols('a',positive=True)
ue=(1+sp.erf(x/(2*sp.sqrt(a*t))))/2; print('Q228 heat',sp.simplify(sp.diff(ue,t)-a*sp.diff(ue,x,2)))
print('Q228 value at x=sqrt(4at) ->', float((1+erf(1))/2))
# Q219 example x^2uxx+2xyuxy+y^2uyy: eigen
print('Q219 disc',sp.simplify((2*x*sp.symbols('y'))**2-4*x**2*sp.symbols('y')**2))
# Q231 cos x cos ct
uw=sp.cos(x)*sp.cos(cc*t); print('Q231 wave',sp.simplify(sp.diff(uw,t,2)-cc**2*sp.diff(uw,x,2)))
# Q232 FTCS & upwind amplification
k=np.linspace(0,np.pi,2001)
for r in (0.4,0.5,0.6):
    g=1-4*r*np.sin(k/2)**2; print('FTCS r',r,'max|g|',abs(g).max())
for lam in (0.8,1.0,1.2):
    g=1-lam*(1-np.exp(-1j*k)); print('upwind lam',lam,'max|g|',abs(g).max())
print('BTCS r=5',abs(1/(1+4*5*np.sin(k/2)**2)).max())
# Jacobi spectral radius 5-point, N=32 interior
N=32; print('Jacobi rho',np.cos(np.pi/(N+1)),'SOR opt omega',2/(1+np.sin(np.pi/(N+1))))
# Q233 energy wave check and heat decay mode
print('Q233 heat mode decay',np.exp(-2*np.pi**2*0.1))
# Q224 backward heat growth: k=10, alpha=0.01,t=1
print('Q224 backward growth',np.exp(0.01*100*1), 'k=100',np.exp(0.01*1e4))
# Q229 numbers: string wave speed
print('string c', np.sqrt(100/0.01)); print('thermal alpha water',0.6/(1000*4180),'air',0.026/(1.2*1005))
print('time L=1cm water',0.01**2/1.4e-7,'air',0.01**2/2.2e-5)
print('sound speed shallow g=9.81,h=4000', np.sqrt(9.81*4000))
