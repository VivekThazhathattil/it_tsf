import sympy as sp
from scipy.optimize import brentq
import numpy as np
x,y,C=sp.symbols('x y C')
F=sp.exp(x*y)+x**2+y**2
print(sp.simplify(sp.diff(F,x)-(y*sp.exp(x*y)+2*x)),sp.simplify(sp.diff(F,y)-(x*sp.exp(x*y)+2*y)))
G=sp.log(x)-y**2/x
print(sp.simplify(sp.diff(G,x)-(1/x+y**2/x**2)),sp.simplify(sp.diff(G,y)+2*y/x))
f=lambda t:1-t-2*np.exp(-t)
xs=np.linspace(-20,20,400001); print(f(xs).max(), -np.log(2))
ys=1/(1-x-2*sp.exp(-x)); print(sp.simplify(sp.diff(ys,x)-ys-x*ys**2),ys.subs(x,0))
yl=sp.Function('y'); K,r,A=sp.symbols('K r A',positive=True)
yy=K/(1+A*sp.exp(-r*x)); print(sp.simplify(sp.diff(yy,x)-r*yy*(1-yy/K)))
y3=1/(x*sp.sqrt(C-x**2)); print(sp.simplify(x*sp.diff(y3,x)+y3-x**4*y3**3))
