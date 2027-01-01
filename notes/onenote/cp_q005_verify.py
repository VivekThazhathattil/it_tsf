import numpy as np
# Q49: x(y)=y(ln y+C) solves dx/dy=(x+y)/y
y=np.linspace(0.5,3,7);C=0.7;X=y*(np.log(y)+C);dX=np.log(y)+C+1
print(np.abs(dX-(X+y)/y).max())
# Q56 Picard iterates as polynomial coefficients
from numpy.polynomial import polynomial as P
p=np.array([1.])
for n in range(5):
    p=P.polyadd([1.],P.polyint(p)); print(p)
x=1.0;print(sum(x**k/np.math.factorial(k) for k in range(6)) if hasattr(np,'math') else 0, np.e)
# Q58 y=1/(1-x)
x=np.linspace(-2,.9,9);yy=1/(1-x);print(np.abs(np.gradient(yy,x,edge_order=2)-yy**2).max()/yy.max()**2)
# Q50 best h for y'=y^2 about y0=1: maximise b/(1+b)^2
b=np.linspace(0.01,5,5000);print((b/(1+b)**2).max(),b[np.argmax(b/(1+b)**2)])
# Q54 x^{1/3} on [0,d]: slope ratio
for d in [1e-1,1e-3,1e-6]:print(d,d**(1/3)/d)
