import numpy as np, sympy as sp
from scipy import optimize, integrate
Hb=lambda p:-(p*np.log2(p)+(1-p)*np.log2(1-p))
r=optimize.minimize_scalar(lambda p:-Hb(p)/(1+p),bounds=(1e-6,1-1e-6),method='bounded');phi=(1+5**.5)/2
print('P497 p*',r.x,(3-5**.5)/2,'rate',-r.fun,np.log2(phi))
# P499 on [0,3], alpha=0.4
a=3.0;al=0.4
def mom(l):
    Z=integrate.quad(lambda x:np.exp(l*np.exp(-x)),0,a)[0];M=integrate.quad(lambda x:np.exp(l*np.exp(-x)-x),0,a)[0];return M/Z
print('P499 range',(np.exp(-a)),1,'mean at 0',mom(0.0),(1-np.exp(-a))/a)
l=optimize.brentq(lambda l:mom(l)-al,-50,50);Z=integrate.quad(lambda x:np.exp(l*np.exp(-x)),0,a)[0]
f=lambda x:np.exp(l*np.exp(-x))/Z
print('lambda',l,'norm',integrate.quad(f,0,a)[0],'h nats',-integrate.quad(lambda x:f(x)*np.log(f(x)),0,a)[0],'uniform',np.log(a))
# P505
r_,al_=sp.symbols('r alpha');K3=sp.Matrix([[1,r_,al_],[r_,1,r_],[al_,r_,1]]);K2=sp.Matrix([[1,r_],[r_,1]])
q=sp.simplify(K3.det()/K2.det());print('P505',q,sp.simplify(q.subs(r_,0)))
for A in [0.5]:
    rs=np.linspace(-.9,.9,3601);v=[float(q.subs({al_:A,r_:x})) for x in rs if abs(x)<1];print('max over r',max(v),rs[int(np.argmax(v))],1-A*A)
# S check AR2 spectrum
A=0.5;lam=np.linspace(-np.pi,np.pi,400001);S=(1-A*A)/abs(1-A*np.exp(-2j*lam))**2
print(np.trapz(S,lam)/2/np.pi,np.trapz(S*np.cos(2*lam),lam)/2/np.pi,np.trapz(S*np.cos(lam),lam)/2/np.pi)
print('P505 rate bits',.5*np.log2(2*np.pi*np.e*(1-A*A)))
# P496 example
print('P496',2**(2*1.0)/(2*np.pi*np.e))
