import sympy as sp
x,t,C=sp.symbols('x t C'); y=sp.Function('y'); Q=sp.Function('Q')
print(sp.dsolve(y(x).diff(x)-y(x)-sp.exp(x),y(x)))
print(sp.dsolve(y(x).diff(x)-y(x)+y(x)**2,y(x)))
print(sp.dsolve(Q(t).diff(t)-1+Q(t)/50,Q(t),ics={Q(0):0}))
F=x**2*sp.symbols('y')+x*sp.symbols('y')**2; Y=sp.symbols('y')
print(sp.diff(F,x)-(2*x*Y+Y**2), sp.diff(F,Y)-(x**2+2*x*Y))
M=-Y/(x**2+Y**2);N=x/(x**2+Y**2);print(sp.simplify(sp.diff(M,Y)-sp.diff(N,x)))
# Q23 example: (x+y^2)dx+... skip; check y dx+(x^2 y - x)dy... use (3xy+y^2)dx+(x^2+xy)dy
M=3*x*Y+Y**2;N=x**2+x*Y;f=sp.simplify((sp.diff(M,Y)-sp.diff(N,x))/N);print(f)
mu=x;print(sp.diff(mu*M,Y)-sp.diff(mu*N,x))
