import sympy as sp
x,y,th=sp.symbols('x y theta',real=True)
# 1 hyperbolic example u_xx - x^2 u_yy = 0, xi=y+x^2/2, eta=y-x^2/2
xi,eta=sp.symbols('xi eta'); F=sp.Function('F')
u=F(y+x**2/2,y-x**2/2)
expr=sp.simplify((sp.diff(u,x,2)-x**2*sp.diff(u,y,2)).doit())
print('ex1',expr)
# 2 parabolic example u_xx+2u_xy+u_yy with xi=x-y, eta=y
G=sp.Function('G'); v=G(x-y,y)
print('ex2',sp.simplify((sp.diff(v,x,2)+2*sp.diff(v,x,y)+sp.diff(v,y,2)).doit()))
# 3 rotation
A,B,C=sp.symbols('A B C'); w=sp.Function('w')
xs,ys=sp.symbols('xs ys')
X=xs*sp.cos(th)-ys*sp.sin(th); Y=xs*sp.sin(th)+ys*sp.cos(th)
# principal form via derivative operators
ux=lambda f:sp.cos(th)*sp.diff(f,xs)-sp.sin(th)*sp.diff(f,ys)
uy=lambda f:sp.sin(th)*sp.diff(f,xs)+sp.cos(th)*sp.diff(f,ys)
W=w(xs,ys)
Pp=sp.expand(A*ux(ux(W))+B*ux(uy(W))+C*uy(uy(W)))
cb=sp.simplify(Pp.coeff(sp.Derivative(W,xs,ys)))
print('Bt',sp.simplify(cb-((C-A)*sp.sin(2*th)+B*sp.cos(2*th))))
ca=Pp.coeff(sp.Derivative(W,(xs,2))); cc=Pp.coeff(sp.Derivative(W,(ys,2)))
t=sp.atan(sp.Rational(3)/(sp.Rational(1)-sp.Rational(2)))/2  # A=1,C=2,B=3? tan2th=B/(A-C)=-3
sub={A:1,B:3,C:2}
th0=sp.atan2(3,1-2)/2
print('Bt(th0)',sp.N(((C-A)*sp.sin(2*th)+B*sp.cos(2*th)).subs(sub).subs(th,th0)))
print('eig',sp.Matrix([[1,sp.Rational(3,2)],[sp.Rational(3,2),2]]).eigenvals(), 'Delta',9-8)
print('At,Ct at th0',[sp.N(e.subs(sub).subs(th,th0)) for e in (ca,cc)])
# 4 Tricomi characteristic
yy=sp.symbols('yy',negative=True); xi_=x+sp.Rational(2,3)*(-yy)**sp.Rational(3,2)
print('tricomi',sp.simplify(yy*sp.diff(xi_,x)**2+sp.diff(xi_,yy)**2))
# 5 Cauchy Laplace
n=sp.symbols('n',positive=True); uu=sp.sin(n*x)*sp.sinh(n*y)/n
print('lap',sp.simplify(sp.diff(uu,x,2)+sp.diff(uu,y,2)),sp.diff(uu,y).subs(y,0))
# 6 energy heat
print('disc', [ (4-4*s) for s in (0.5,1,2)])
