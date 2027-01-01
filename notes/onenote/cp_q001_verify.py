import sympy as sp
x,k,r,K,A,t,c0,M,a=sp.symbols('x k r K A t c0 M a',positive=True)
y=sp.Function('y')
Y=(x+k)/(1-k*x); print(sp.simplify(sp.diff(Y,x)-(1+Y**2)/(1+x**2)))
Yi=-1/x; print(sp.simplify(sp.diff(Yi,x)-(1+Yi**2)/(1+x**2)))
P=K/(1+A*sp.exp(-r*t)); print(sp.simplify(sp.diff(P,t)-r*P*(1-P/K)))
ya=(2*(x-a)/3)**sp.Rational(3,2); print(sp.simplify(sp.diff(ya,x)-ya**sp.Rational(1,3)))
c1=M/2+(c0-M/2)*sp.exp(-2*k*t); print(sp.simplify(sp.diff(c1,t)+k*(2*c1-M)))
Y12=(x**5-1)/(5*x**2); print(sp.simplify(sp.diff(Y12,x)+2/x*Y12-x**2), Y12.subs(x,1))
