import sympy as sp
x,s=sp.symbols('x s',positive=True)
# Q98: y''+y=tan x
yp=-sp.cos(x)*sp.log(sp.sec(x)+sp.tan(x))
print('Q98',sp.simplify(sp.diff(yp,x,2)+yp-sp.tan(x)))
# Q100: y''-3y'+2y=e^x+x^2 ; particular -x e^x + x^2/2+3x/2+7/4
yp=-x*sp.exp(x)+x**2/2+sp.Rational(3,2)*x+sp.Rational(7,4)
print('Q100',sp.simplify(sp.diff(yp,x,2)-3*sp.diff(yp,x)+2*yp-sp.exp(x)-x**2))
# Q100/102 resonance y''+w^2 y=cos(wx): yp=x sin(wx)/(2w)
w=sp.symbols('w',positive=True)
yp=x*sp.sin(w*x)/(2*w)
print('Q102',sp.simplify(sp.diff(yp,x,2)+w**2*yp-sp.cos(w*x)))
# Q103 G kernel for y''+y=g: sin(x-xi)
y1,y2=sp.cos(x),sp.sin(x); W=1
G=(y1.subs(x,s)*y2-y2.subs(x,s)*y1)/W
print('Q103',sp.simplify(G-sp.sin(x-s)), sp.simplify(sp.diff(G,x).subs(x,s)))
# Q105 resonance
eps=sp.symbols('eps',positive=True)
yp=eps*x*sp.sin(w*x)/(2*w)
print('Q105',sp.simplify(sp.diff(yp,x,2)+w**2*yp-eps*sp.cos(w*x)))
# Q109
for f in [sp.exp(-x),x*sp.exp(-x)]: print('Q109',sp.simplify(f.diff(x,2)+2*f.diff(x)+f))
# Q110
for f in [x,x**2]: print('Q110',sp.simplify(x**2*f.diff(x,2)-2*x*f.diff(x)+2*f))
# Q111
for f in [x, x/2*sp.log((1+x)/(1-x))-1]:
    print('Q111',sp.simplify((1-x**2)*f.diff(x,2)-2*x*f.diff(x)+2*f))
print(sp.apart(1/(x**2*(1-x**2))))
# Q117 Legendre l=2 reduction: second solution = y1*int 1/(p y1^2), check ODE
y1=(3*x**2-1)/2
v=sp.integrate(sp.apart(1/((1-x**2)*y1**2),x),x)
f=y1*v
print('Q117',sp.simplify((1-x**2)*f.diff(x,2)-2*x*f.diff(x)+6*f))
# Q117 Bessel nu=1/2: J=sin x/sqrt x ; y2=J int dx/(x J^2)=J*int dx/sin^2 = -J cot x
J=sp.sin(x)/sp.sqrt(x); f=J*sp.integrate(1/(x*J**2),x); print(sp.simplify(f))
print('Q117b',sp.simplify(x**2*f.diff(x,2)+x*f.diff(x)+(x**2-sp.Rational(1,4))*f))
# Q114 example: y'''-y''... roots: (D-1)^3 y=0 via reduction: y1=e^x, u=(y/y1)' satisfies u''=0
v=sp.Function('v')
y=v(x)*sp.exp(x)
L=lambda y:y.diff(x,3)-3*y.diff(x,2)+3*y.diff(x)-y
print('Q114',sp.simplify(L(y)*sp.exp(-x)))
