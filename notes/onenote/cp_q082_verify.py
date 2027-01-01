import sympy as sp, numpy as np
y,h,U,lam,mu,G=sp.symbols('y h U lambda mu G',positive=True)
# slip Couette-Poiseuille: mu u''=-G... use dp/dx=-G
a,b=sp.symbols('a b')
u=-(-G)/(2*mu)*0+G/(2*mu)*(-y**2)+a*y+b  # mu u''=-G
u=-G*y**2/(2*mu)+a*y+b
sol=sp.solve([u.subs(y,0)-0-lam*sp.diff(u,y).subs(y,0),u.subs(y,h)-U+lam*sp.diff(u,y).subs(y,h)],[a,b])
us=sp.simplify(u.subs(sol)); print('slip',us)
print('couette',sp.simplify(us.subs(G,0)-U*(y+lam)/(h+2*lam)))
q=sp.simplify(sp.integrate(us,(y,0,h))); print('Q',sp.expand(q))
print('Poiseuille slip Q/(Gh^3/12mu)',sp.simplify(q.subs(U,0)/(G*h**3/(12*mu))))
# Couette energy
print(sp.simplify(sp.integrate(mu*(U/h)**2,(y,0,h))-mu*U**2/h))
# numbers
print('Couette water tau',1e-3*0.1/2e-3,'P',1e-3*0.1**2/2e-3)
Ub=0.05;h_=2e-3;m=1e-3;Gp=12*m*Ub/h_**2;print('G',Gp,'tau_w',Gp*h_/2,'power',Gp*Ub*h_)
print('oil P',0.1*1/0.002)
print('slip 0.1h: u0/U',0.1/1.2,'tau ratio',1/1.2,'Q ratio Poiseuille',1+6*0.1)
print('R^4 0.8',0.8**4,1/0.8**4)
n=7;print('turb Umax/Ub',(n+1)*(2*n+1)/(2*n*n))
r=sp.symbols('r');print('beta pipe',sp.integrate(2*(1-r**2)**2*2*r,(r,0,1))/1 if False else sp.integrate(4*(1-r**2)**2*2*r,(r,0,1)))
# TC torque
Ri,Ro,L,Om,mu_=0.020,0.021,0.06,10,0.1
T=4*np.pi*mu_*L*Ri**2*Ro**2*Om/(Ro**2-Ri**2);Tn=mu_*2*np.pi*Ri**3*L*Om/(Ro-Ri);print('T',T,'narrow',Tn,'recovered mu',T*(Ro**2-Ri**2)/(4*np.pi*L*Ri**2*Ro**2*Om))
# lubrication
print('Couette flux',U*h/2)
# Rayleigh eta=0.5, mu=0
eta=0.5;R1=1.0;R2=2.0;O1=1.0;A=O1*(0-eta**2)/(1-eta**2);B=O1*R1**2/(1-eta**2)
rr=np.linspace(R1,R2,5);Gam=A*rr**2+B;print('Gam',Gam,'u(R1)',A*R1+B/R1,'u(R2)',A*R2+B/R2)
kap2=4*A*Gam/rr**2;print('kappa2',kap2, -4/3)
# Keplerian
print('entrance',0.05*1000*0.01,0.05*2000)
print('Re microfluidic',1000*1e-3*100e-6/1e-3)
