import numpy as np, sympy as sp, mpmath as mp
from scipy import integrate
# Stokes sphere: field, no-slip, div, Stokes eq, split of drag, dissipation = F*U
x,y,z=sp.symbols('x y z',real=True); a,U,mu=1,1,1
r=sp.sqrt(x**2+y**2+z**2); X=sp.Matrix([x,y,z]); Uv=sp.Matrix([0,0,U])
u=Uv-sp.Rational(3,4)*a*(Uv/r+(Uv.dot(X))*X/r**3)-sp.Rational(1,4)*a**3*(Uv/r**3-3*(Uv.dot(X))*X/r**5)
div=sum(sp.diff(u[i],v) for i,v in enumerate((x,y,z)))
pt={x:0.7,y:-0.4,z:1.3}
print('div',float(div.subs(pt)))
p=-sp.Rational(3,2)*mu*a*Uv.dot(X)/r**3
res=[float((mu*sum(sp.diff(u[i],v,2) for v in (x,y,z))-sp.diff(p,[x,y,z][i])).subs(pt)) for i in range(3)]
print('Stokes residual',res)
print('noslip',[float(c.subs({x:0.6,y:0.0,z:0.8})) for c in u])
J=u.jacobian([x,y,z]); E=(J+J.T)/2; Phi=2*mu*sum(E[i,j]**2 for i in range(3) for j in range(3))
f=sp.lambdify((x,y,z),Phi,'numpy')
g=lambda rr,th:f(rr*np.sin(th),0.0,rr*np.cos(th))*2*np.pi*rr**2*np.sin(th)
val,err=integrate.dblquad(lambda th,rr:g(rr,th),1,np.inf,0,np.pi)
print('dissipation',val,'6pi',6*np.pi)
print('pressure drag',2*np.pi,'viscous',4*np.pi)
# Laplace inversion of exp(-a sqrt(s))/s
aa,nu_,t_=0.8,1.0,0.5
print(mp.invertlaplace(lambda s:mp.e**(-aa*mp.sqrt(s))/s,t_,method='talbot'),mp.erfc(aa/(2*mp.sqrt(t_))))
print('erfcinv(0.01)*2',2*float(mp.findroot(lambda v:mp.erfc(v)-0.01,1.8)))
# Stokes third problem
y_,t,G,w,nu=sp.symbols('y t G omega nu',positive=True); d=sp.sqrt(2*nu/w)
uu=G/w*(sp.sin(w*t)-sp.exp(-y_/d)*sp.sin(w*t-y_/d))
print('PDE res',sp.simplify(sp.diff(uu,t)-G*sp.cos(w*t)-nu*sp.diff(uu,y_,2)),'wall',sp.simplify(uu.subs(y_,0)))
tau=sp.simplify(sp.diff(uu,y_).subs(y_,0))
cand=G*d/sp.sqrt(2)*sp.cos(w*t-sp.pi/4)
print('tau/rho/cand',sp.simplify(tau-cand))
# Stokes 2: vorticity form
U0=1;u2=sp.exp(-y_/d)*sp.cos(w*t-y_/d); om=-sp.diff(u2,y_)
c=sp.sqrt(2)/d*sp.exp(-y_/d)*sp.cos(w*t-y_/d+sp.pi/4)
print('om',sp.simplify(sp.expand_trig(om-c)), float((om-c).subs({y_:0.3,t:0.2,w:2.0,nu:0.1})))
# Stokes1 vorticity satisfies diffusion
om1=1/sp.sqrt(sp.pi*nu*t)*sp.exp(-y_**2/(4*nu*t)); print('om1',sp.simplify(sp.diff(om1,t)-nu*sp.diff(om1,y_,2)))
# numbers
nu_w=1e-6;a_=10e-6;Us=2*a_**2*1650*9.81/(9e-3);print('settling',Us,2*a_*Us/nu_w,nu_w/Us/a_)
print('Stokes layer water 1Hz mm',1e3*np.sqrt(2*1e-6/(2*np.pi)),' water 100 Hz',1e3*np.sqrt(2*1e-6/(2*np.pi*100)))
print('tdelay: lag over 1 delta in rad 1; wavelength 2pi delta',2*np.pi, 'speed omega*delta')
print('amplitude at y=2pi delta',np.exp(-2*np.pi))
