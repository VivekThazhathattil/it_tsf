import numpy as np, sympy as sp
from scipy.integrate import quad
x,y,z=sp.symbols('x y z')
div=sp.diff(4*x**2*y,x)+sp.diff(x*y*z,y)+sp.diff(y*z**2,z)
print('P635 vol',sp.integrate(div,(x,0,1),(y,0,1),(z,0,1)),'surf',2+sp.Rational(1,4)+sp.Rational(1,2))
g=9.81;h0=2;ratio=100
print('P638 T',ratio*np.sqrt(2*h0/g),'with exact',ratio*np.sqrt(2*h0/g)*np.sqrt(1-1/ratio**2))
a=40**2/(2*g);zv=2-a/4;rb2=-zv/a;rt2=(4-zv)/a
print('P639 a',a,'zv',zv,'rb2',rb2,'rt2',rt2,'area',np.pi*rb2)
airv=0.5*np.pi*(rt2*(4-zv)-rb2*(-zv));print('air',airv,'should',np.pi)
for rho in (101325/(287.05*298.15),1.18,1.2):
    v=np.sqrt(4000/rho);print('P640 rho',rho,'v',v,'Gamma',2*np.pi*15*v)
print('P640b r',15*np.sqrt(2000/500),'t',(15*np.sqrt(4)-15)/25)
I=quad(lambda f:np.sin(2*f)/f-np.sin(f)**2/f**2,1e-12,np.pi)[0];print('P649 I',I)
# P649 direct numerical drag with polar surface
m=200;U=10
th=np.linspace(1e-6,np.pi-1e-6,200001)
r=m*(np.pi-th)/(2*np.pi*U*np.sin(th))
q2=(U*np.cos(th)+m/(2*np.pi*r))**2+(U*np.sin(th))**2
p=0.5*1.0*(U**2-q2);yy=r*np.sin(th)
print('P649 drag/rho', 2*np.trapz(p,yy), ' scale',0.5*U**2*m/U)
print('P650 xs',-m/(2*np.pi*U),'width',m/U,'m/2pi',m/2/np.pi,'dpsi',m/20)
# P648
eps=1e-4;G=1.0;zz=0.7+0.4j
w=-1j*G/(2*np.pi)*(np.log(zz+1j*eps)-np.log(zz-1j*eps));print('P648',w,G*eps/(np.pi*zz))
# P641
R,X,A=sp.symbols('R X A');uphi=A*R*X
print('P641',-sp.diff(uphi,X),sp.simplify(sp.diff(R*uphi,R)/R),sp.simplify(sp.diff(R*(-A*R),R)/R+sp.diff(2*A*X,X)))
