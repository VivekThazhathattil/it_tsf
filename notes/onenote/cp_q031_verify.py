import numpy as np
from math import factorial,sqrt
R=lambda z:sum(z**k/factorial(k) for k in range(5))
print([abs(R(z)) for z in(-2.78,-2.79,-10,-100)])
zs=np.linspace(-5,0,500001);print(zs[np.abs(R(zs))<=1][0])
for z in(-1,-10,-1000):print(z,1/(1-z),(1+z/2)/(1-z/2))
def Rz(A,b,z):
    s=len(b);return 1+z*b@np.linalg.solve(np.eye(s)-z*A,np.ones(s))
A=np.array([[5/12,-1/12],[3/4,1/4]]);b=np.array([3/4,1/4])
print('radau',[Rz(A,b,z) for z in(-1e3,-1e6)])
s3=sqrt(3);A=np.array([[1/4,1/4-s3/6],[1/4+s3/6,1/4]]);b=np.array([.5,.5])
print('gauss',[Rz(A,b,z) for z in(-1e3,-1e6)])
g=1-1/sqrt(2);A=np.array([[g,0],[1-g,g]]);b=np.array([1-g,g])
print('sdirk',[Rz(A,b,z) for z in(-1e3,-1e6)], Rz(A,b,-.01),np.exp(-.01))
gm=2-sqrt(2)
def Rtb(z):
    y1=(1+gm*z/2)/(1-gm*z/2)
    a=1/(gm*(2-gm));c=(1-gm)**2/(gm*(2-gm));d=(1-gm)/(2-gm)
    return (a*y1-c)/(1-d*z)
print('trbdf2',[Rtb(z) for z in(-1e3,-1e6,-1e-3)],np.exp(-1e-3))
for z in(-1,-1e3,-1e6):print('bdf2',z,abs(np.roots([3-2*z,-4,1])))
print('bdf3 max|root| on imag axis',max(abs(np.roots([11/6-1j*y,-3,3/2,-1/3])).max() for y in np.linspace(.1,4,400)))
print('bdf2 same',max(abs(np.roots([3-2*1j*y,-4,1])).max() for y in np.linspace(.1,50,400)))
# Fisher Gaussian mean
th=0.3;x=np.random.default_rng(0).normal(th,2,10**6);print(np.mean(((x-th)/4)**2),1/4)
print('H fair coin',-2*.5*np.log2(.5))
# FD step-size: diffusion dt<dx^2/(2D); eig of 1D Laplacian
N=100;dx=1/N;lam=-4/dx**2;print(lam,'rxn eps=1e-3 ->',-1e3)
