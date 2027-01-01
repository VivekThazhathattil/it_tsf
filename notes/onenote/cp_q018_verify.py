import sympy as sp, numpy as np, mpmath as mp
x,t,a,al,c,tau=sp.symbols('x t a alpha c tau',positive=True)
k=x/(2*sp.sqrt(sp.pi*al)*t**sp.Rational(3,2))*sp.exp(-x**2/(4*al*t))
print('kernel solves heat eq:',sp.simplify(sp.diff(k,t)-al*sp.diff(k,x,2)))
# numeric Laplace transform of kernel vs exp(-x sqrt(s/alpha))
mp.mp.dps=20
kf=lambda tt,xx,aa:xx/(2*mp.sqrt(mp.pi*aa)*tt**1.5)*mp.exp(-xx**2/(4*aa*tt))
for s in [0.5,2.0]:
    print('LT kernel',mp.quad(lambda tt:mp.exp(-s*tt)*kf(tt,1.3,0.7),[0,1,mp.inf]),mp.exp(-1.3*mp.sqrt(s/0.7)))
# Talbot inversion of e^{-x sqrt(s)}/s -> erfc(x/(2 sqrt t))
print('Talbot',mp.invertlaplace(lambda s:mp.exp(-1.3*mp.sqrt(s))/s,2.0,method='talbot'),mp.erfc(1.3/(2*mp.sqrt(2.0))))
# Bromwich check with pole: 1/((s-1)(s+2)) -> (e^t-e^-2t)/3
print('pf',mp.invertlaplace(lambda s:1/((s-1)*(s+2)),1.5,method='talbot'),(mp.e**1.5-mp.e**-3)/3)
# d'Alembert: u=sin(pi x)cos(c pi t) for c=2, and value at (1,1) and (1/2,1/8)
u=lambda X,T,C:0.5*(np.sin(np.pi*(X-C*T))+np.sin(np.pi*(X+C*T)))
print('u(1,1) c=1,2,4:',[round(u(1,1,C),12) for C in (1,2,4)])
print('u(.5,.125) c=1,2,4:',[round(u(.5,.125,C),6) for C in (1,2,4)])
# wave eq residual
X,T=sp.symbols('X T');uu=sp.sin(sp.pi*X)*sp.cos(2*sp.pi*T);print('wave resid',sp.simplify(sp.diff(uu,T,2)-4*sp.diff(uu,X,2)))
# Burgers breaking time f=exp(-x^2)
f=lambda z:np.exp(-z**2);xi=np.linspace(-3,3,600001);fp=np.gradient(f(xi),xi);print('t_s',-1/fp.min(),np.exp(.5)/np.sqrt(2))
# rarefaction fan check, uL=0,uR=1 : u=x/t satisfies u_t+u u_x=0
print('fan',sp.simplify(sp.diff(x/t,t)+(x/t)*sp.diff(x/t,x)))
# shallow water Riemann invariants
g,h,uv=sp.symbols('g h u',positive=True)
R=uv+2*sp.sqrt(g*h);lam=uv+sp.sqrt(g*h)
# (R)_t = R_h h_t + R_u u_t with h_t=-(u h_x+h u_x), u_t=-(g h_x+u u_x)
hx,ux=sp.symbols('hx ux')
Rt=sp.diff(R,h)*(-(uv*hx+h*ux))+sp.diff(R,uv)*(-(g*hx+uv*ux))
print('SW R+:',sp.simplify(Rt+lam*(sp.diff(R,h)*hx+sp.diff(R,uv)*ux)))
# thermoelastic dispersion determinant
E,rho,kap,s,b,gm,l=sp.symbols('E rho kappa s beta gamma lambda')
d=sp.Matrix([[E*l**2-rho*s**2,b*l],[gm*s*l,kap*l**2-s]]).det();print(sp.expand(d))
# Gaussian L2 uniqueness barrier phi=x^2+2 alpha t
phi=x**2+2*al*t;print('barrier',sp.diff(phi,t)-al*sp.diff(phi,x,2))
# heat kernel mass and equation
G=sp.exp(-x**2/(4*al*t))/sp.sqrt(4*sp.pi*al*t);print(sp.integrate(G,(x,-sp.oo,sp.oo)),sp.simplify(sp.diff(G,t)-al*sp.diff(G,x,2)))
# wave Green: s^2U - c^2U_xx = delta -> (1/2c)H(ct-|x|): LT check numeric
cc=1.7;xx=0.9;s=1.3
print('LT wave',mp.quad(lambda tt:mp.exp(-s*tt)/(2*cc),[abs(xx)/cc,mp.inf]),mp.exp(-s*xx/cc)/(2*cc*s))
