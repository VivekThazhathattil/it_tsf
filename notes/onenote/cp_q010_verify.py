import sympy as sp
x,t,s,lam=sp.symbols('x t s lambda',positive=True)
# Q147
y1=sp.exp(-x**2/2); y2=y1*sp.integrate(sp.exp(sp.Symbol('u')**2/2),(sp.Symbol('u'),0,x)) if False else None
print(sp.series(sp.exp(-x**2/2),x,0,8))
f=sp.exp(-x**2/2)*sp.Integral(sp.exp(sp.Symbol('u')**2/2),(sp.Symbol('u'),0,x))
print(sp.series(sp.exp(-x**2/2)*sum(x**(2*k+1)/(2**k*sp.factorial(k)*(2*k+1)) for k in range(6)),x,0,9))
# check ODE for y2 via series
S=sp.series(sp.exp(-x**2/2)*sum(x**(2*k+1)/(2**k*sp.factorial(k)*(2*k+1)) for k in range(6)),x,0,10).removeO()
print(sp.expand(sp.diff(S,x,2)+x*sp.diff(S,x)+S))
# Q152 Bessel series check
nu=sp.Symbol('nu')
J=sum((-1)**k/(sp.factorial(k)*sp.gamma(k+nu+1))*(x/2)**(2*k+nu) for k in range(5))
r=sp.simplify(x**2*sp.diff(J,x,2)+x*sp.diff(J,x)+(x**2-nu**2)*J)
print(sp.simplify(r.subs(nu,sp.Rational(1,3)).subs(x,0.1)))  # ~ truncation O(x^10)
# Q153 Laguerre N=3
N=3
L=sum((-1)**n*sp.binomial(N,n)*x**n/sp.factorial(n) for n in range(N+1))
print(sp.simplify(x*sp.diff(L,x,2)+(1-x)*sp.diff(L,x)+N*L))
print([ (n, sp.Rational((-1)**n*sp.factorial(N),sp.factorial(N-n)*sp.factorial(n)**2)) for n in range(N+1)])
# Laplace
print(sp.laplace_transform(sp.exp(-2*t)*(sp.cos(t)+2*sp.sin(t)),t,s,noconds=True).simplify(), sp.simplify((s+4)/(s**2+4*s+5)))
print(sp.inverse_laplace_transform(1/(s**2*(s+1)),s,t))
y=sp.Heaviside(t-sp.pi)*(1-sp.cos(t-sp.pi))
print(sp.simplify(sp.diff(y,t,2)+y-sp.Heaviside(t-sp.pi)))
Y=sp.exp(-sp.pi*s)/(s*(s**2+1)); print(sp.simplify(sp.laplace_transform(y,t,s,noconds=True)-Y))
yy=sp.exp(-2*t)*(sp.cos(t)+2*sp.sin(t)); print(sp.simplify(yy.diff(t,2)+4*yy.diff(t)+5*yy), yy.subs(t,0), yy.diff(t).subs(t,0))
print(sp.integrate(sp.Symbol('u')*sp.exp(-(t-sp.Symbol('u'))),(sp.Symbol('u'),0,t)).simplify())
