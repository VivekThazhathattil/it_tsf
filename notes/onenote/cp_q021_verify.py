import numpy as np, sympy as sp
# Q345 Poisson kernel
r,a=0.7,1.3
P=1+2*sum(r**n*np.cos(n*a) for n in range(1,400)); print(P,(1-r**2)/(1-2*r*np.cos(a)+r**2))
from scipy.integrate import quad
print(quad(lambda x:(1-r**2)/(1-2*r*np.cos(x)+r**2),0,2*np.pi)[0]/(2*np.pi))
th=0.6; f=lambda p:np.cos(2*p)+0.5*np.sin(p)
u=lambda r,th:quad(lambda p:(1-r**2)/(1-2*r*np.cos(th-p)+r**2)*f(p),0,2*np.pi,limit=400)[0]/(2*np.pi)
print(u(.5,th), .25*np.cos(2*th)+.5*.5*np.sin(th), u(0.999,th), f(th), u(0,0))
# FD coefficient solving
def stencil(offs,d):
    A=sp.Matrix([[sp.Rational(o)**k for o in offs] for k in range(len(offs))])
    b=sp.Matrix([sp.factorial(d) if k==d else 0 for k in range(len(offs))])
    return A.LUsolve(b).T
print(stencil([0,1,2],1), stencil([-2,-1,0,1,2],1), stencil([-2,-1,0,1,2],2), stencil([0,1,2],2), stencil([0,1,2,3],2))
# error table f=sin at x=1
f=np.sin; x=1; d=np.cos(x); d2=-np.sin(x)
for h in [0.1,0.05,0.025]:
    F=(f(x+h)-f(x))/h-d; C=(f(x+h)-f(x-h))/(2*h)-d; O2=(-3*f(x)+4*f(x+h)-f(x+2*h))/(2*h)-d
    C5=(-f(x+2*h)+8*f(x+h)-8*f(x-h)+f(x-2*h))/(12*h)-d
    S2=(f(x+h)-2*f(x)+f(x-h))/h**2-d2; S1=(f(x)-2*f(x+h)+f(x+2*h))/h**2-d2
    S4=(-f(x+2*h)+16*f(x+h)-30*f(x)+16*f(x-h)-f(x-2*h))/(12*h**2)-d2
    print(h,F,C,O2,C5,S2,S1,S4, -h/2*d2*-1)
# compact check: Taylor residual order
h=0.1; xs=np.linspace(0,2*np.pi,2001)
for h in [0.2,0.1,0.05]:
    x=1.0
    lhs=0.25*np.cos(x-h)+np.cos(x)+0.25*np.cos(x+h); rhs=0.75/h*(np.sin(x+h)-np.sin(x-h)); print(h,lhs-rhs)
# stability amplification, nu=0.5, theta=pi
nu=0.5
th=np.linspace(0,np.pi,200001)
G=lambda s:abs(s)
print(max(abs(1-nu*(np.exp(1j*th)-1))), max(abs(1-nu*(1-np.exp(-1j*th)))), max(abs(1-1j*nu*np.sin(th))))
# upwind modified eq: coefficient of error (a h/2) with a=1,h=0.01 ; leading trunc coefficient for central: h^2/6
print(0.5*1*0.01, 0.01**2/6)
