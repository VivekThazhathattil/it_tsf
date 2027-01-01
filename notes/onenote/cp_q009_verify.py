import sympy as sp
x=sp.symbols('x',positive=True); C1,C2=sp.symbols('C1 C2'); m=sp.symbols('m')
def chk(eq,y): print(sp.simplify(eq(y)))
chk(lambda y:x**2*y.diff(x,2)-3*x*y.diff(x)+4*y, C1*x**2+C2*x**2*sp.log(x))
chk(lambda y:x**2*y.diff(x,2)+5*x*y.diff(x)+4*y, (C1+C2*sp.log(x))/x**2)
chk(lambda y:x**2*y.diff(x,2)+x*y.diff(x)+y, C1*sp.cos(sp.log(x))+C2*sp.sin(sp.log(x)))
# Q129 example x^2y''-2y=x^3 -> yp=x^3/4, yh=x^2,1/x
yp=x**3/4; print(sp.simplify(x**2*yp.diff(x,2)-2*yp-x**3), sp.factor(m*(m-1)-2))
# Q130
f=lambda k:sp.ff(m,k)
print(sp.factor(f(3)-3*f(2)+6*m-6), sp.factor(f(4)-2*f(3)+f(2)), sp.solve(m**2-7*m+11,m))
# check third-order solution
for yy in [x,x**2,x**3]: print(sp.simplify(x**3*yy.diff(x,3)-3*x**2*yy.diff(x,2)+6*x*yy.diff(x)-6*yy))
# fourth order: roots 0,1,(7+-sqrt5)/2
for r in [0,1,(7+sp.sqrt(5))/2,(7-sp.sqrt(5))/2]:
    yy=x**r; print(sp.simplify((x**4*yy.diff(x,4)-2*x**3*yy.diff(x,3)+x**2*yy.diff(x,2))/x**r))
a,b,c=sp.symbols('a b c'); t=sp.symbols('t'); Y=sp.Function('Y')
yy=Y(sp.log(x)); e=x**3*yy.diff(x,3)+a*x**2*yy.diff(x,2)+b*x*yy.diff(x)+c*yy
print(sp.simplify(e.doit()))
# Q131
r=sp.symbols('r',positive=True); u=C1*r+C2/r
print(sp.simplify(r**2*u.diff(r,2)+r*u.diff(r)-u))
# Q137 Stokes I
et=sp.symbols('eta'); f2=sp.erf(et); print(sp.simplify(sp.diff(1*f2.diff(et),et)+2*et*f2.diff(et)))
print(sp.simplify(sp.diff(sp.erfc(et),et,2)+2*et*sp.diff(sp.erfc(et),et)))
# Q138/139 
y1,y2=x,x**2; print(sp.simplify(y1*y2.diff(x)-y2*y1.diff(x)), sp.simplify(y1.diff(x,2)-2/x*y1.diff(x)+2/x**2*y1), sp.simplify(y2.diff(x,2)-2/x*y2.diff(x)+2/x**2*y2))
z=sp.exp(x); print(sp.simplify((x*z).diff(x,2)-2*(x*z).diff(x)+x*z))
# Q143
print(sp.integrate(sp.exp(-2*x),x))
