import numpy as np, sympy as sp
# Q1357 sprinkler
rho,A,r,V=1000,5e-5,0.2,4; print("T fixed",2*rho*A*V*r*V, "omega free",V/r)
# Q1362 turbine
T=200*(0.5*8-0.2*2); w=300*2*np.pi/60; print(T,w,T*w)
# Q1369 HP dissipation
r_,R,G,mu,L=sp.symbols('r R G mu L',positive=True)
u=G/(4*mu)*(R**2-r_**2); Phi=mu*sp.diff(u,r_)**2
E=sp.integrate(2*sp.pi*L*Phi*r_,(r_,0,R)); Q=sp.integrate(2*sp.pi*u*r_,(r_,0,R))
print(sp.simplify(E-G*L*Q), sp.simplify(E))
# Q1370 Brinkman numbers
print("water",1e-3*1/(0.6*10),"oil",0.1*100/(0.15*10),"air 300m/s dT",300**2/(2*1005))
# Q1360 pressure: dp/dr=rho Gamma^2/(4 pi^2 r^3)
Gm,rr,rho_=sp.symbols('Gamma r rho',positive=True)
print(sp.integrate(rho_*Gm**2/(4*sp.pi**2*rr**3),rr))
# Q1379 Bingham plug radius & flow check numerically
G0,ty,mup,Rr=100.,2.0,0.1,0.05; rp=2*ty/G0; print("plug radius",rp, "<R",rp<Rr)
# Q1380 1D power law: d/dy(K|u_y|^(n-1)u_y)=nK|u_y|^(n-1)u_yy
K,n,y=sp.symbols('K n y',positive=True); f=sp.Function('f')(y)
print(sp.simplify(sp.diff(K*f**n,y)-n*K*f**(n-1)*sp.diff(f,y)))
