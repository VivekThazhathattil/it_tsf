import numpy as np, sympy as sp
from scipy.special import erfc
from scipy.integrate import quad
x,xi,k,a,t=sp.symbols('x xi k a t',positive=True)
# Q306 green: solve -y''=f with f=sin(pi x)
G=lambda x,s: min(x,s)*(1-max(x,s))
y=lambda xx: quad(lambda s:G(xx,s)*np.sin(np.pi*s),0,1,points=[xx])[0]
print('Q306',y(0.3),np.sin(np.pi*0.3)/np.pi**2)
# Q311 screened: f=exp(-x^2), check -y''+k^2y=f
kk=1.7;f=lambda s:np.exp(-s*s)
Y=lambda xx:quad(lambda s:np.exp(-kk*abs(xx-s))/(2*kk)*f(s),-30,30,points=[xx])[0]
h=1e-3;print('Q311',-(Y(.4+h)-2*Y(.4)+Y(.4-h))/h**2+kk**2*Y(.4),f(.4))
# Q312 image green zero on y=0
Gi=lambda p,q:-np.log(np.hypot(p[0]-q[0],p[1]-q[1]))/(2*np.pi)+np.log(np.hypot(p[0]-q[0],p[1]+q[1]))/(2*np.pi)
print('Q312',Gi((0.7,0),(0.2,1.3)))
# Q323 coefficients
for n in (1,2,3):print('Q323',n,2/np.pi*quad(lambda s:np.sin(n*np.pi*s),0,1)[0]*np.pi/np.pi*1, (2/(n*np.pi))*(1-(-1)**n))
N=np.arange(1,4001,2);xs=0.3;print('Q323 series',np.sum(4/(N*np.pi)*np.sin(N*np.pi*xs)),'at x=0:',np.sum(4/(N*np.pi)*np.sin(0)))
# Q321 check heat eq erfc
u=lambda xx,tt,al=0.5:erfc(xx/np.sqrt(4*al*tt))
h=1e-4;x0,t0=0.8,0.6
print('Q321',(u(x0,t0+h)-u(x0,t0-h))/(2*h),0.5*(u(x0+h,t0)-2*u(x0,t0)+u(x0-h,t0))/h**2)
# Q322 FTCS
for r in (0.5,0.51):
    th=np.linspace(0,np.pi,1000);print('Q322 r',r,np.max(np.abs(1-4*r*np.sin(th/2)**2)))
# Q316 mean
L=1;f=lambda s:s;a0=quad(f,0,1)[0];print('Q316 mean',a0)
