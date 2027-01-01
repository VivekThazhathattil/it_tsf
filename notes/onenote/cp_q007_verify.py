import sympy as sp
t=sp.symbols('t'); A,B,C,D=sp.symbols('A B C D')
def L(y,c): return sum(ci*sp.diff(y,t,k) for k,ci in enumerate(c))
# Q88
yp=-t**2/2-t/2-sp.Rational(3,4)+sp.exp(3*t)/10
print(sp.simplify(L(yp,[-2,1,1])-(t**2+sp.exp(3*t))))
yp=t*(-sp.Rational(3,4)*sp.cos(2*t)+sp.Rational(1,4)*sp.sin(2*t))
print(sp.simplify(L(yp,[4,0,1])-(sp.cos(2*t)+3*sp.sin(2*t))))
# Q89, Q96
print(sp.simplify(L(-sp.sin(3*t)/8,[1,0,1])-sp.sin(3*t)))
yp=-sp.cos(t)*sp.log(sp.sec(t)+sp.tan(t)); print(sp.simplify(L(yp,[1,0,1])-sp.tan(t)))
# Q87
s=sp.solve(sp.Poly(sp.expand(sp.simplify((L(t**2*sp.exp(t)*(A*t+B),[1,-2,1])-(t+1)*sp.exp(t))/sp.exp(t))),t).coeffs(),[A,B]); print(s)
# Q81 example
print(sp.simplify(L(-t*sp.exp(t),[2,-3,1])-sp.exp(t)))
# Q85
print(L(t**2/2,[0,0,1]), sp.simplify(L(t**2*sp.exp(t)/2,[1,-2,1])-sp.exp(t)), sp.simplify(L(t*sp.sin(t)/2,[1,0,1])-sp.cos(t)))
# Q86 trial for y''+y=t sin t with sample solve
a1,a0,b1,b0=sp.symbols('a1 a0 b1 b0')
yp=t*((a1*t+a0)*sp.cos(t)+(b1*t+b0)*sp.sin(t))
e=sp.expand(L(yp,[1,0,1])-t*sp.sin(t)); print(sp.solve([e.coeff(sp.cos(t),1).coeff(t,k) for k in (0,1)]+[e.coeff(sp.sin(t),1).coeff(t,k) for k in (0,1)],[a1,a0,b1,b0]))
# Q91/ Q75 / Q77 / Q74
print(L(t*sp.exp(-3*t),[9,6,1]), L(sp.exp(-t)*sp.cos(2*t),[5,2,1]).simplify(), L(t*sp.exp(2*t),[4,-4,1]).simplify())
# Q73 Wronskian, Q76
r1,r2,al,be=sp.symbols('r1 r2 al be')
x=sp.symbols('x')
print(sp.simplify(sp.wronskian([sp.exp(r1*x),sp.exp(r2*x)],x)), sp.simplify(sp.wronskian([sp.exp(al*x)*sp.cos(be*x),sp.exp(al*x)*sp.sin(be*x)],x)))
