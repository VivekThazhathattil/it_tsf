import numpy as np
from scipy.integrate import quad
# Q1586: energy per unit length of Rankine vortex, core a, outer R: E = rho G^2/(4 pi)(ln(R/a)+1/2)
G=1.;a=0.01;R=1.
f=lambda r:(0.5*(G*r/(2*np.pi*a**2))**2*2*np.pi*r) if r<a else 0.5*(G/(2*np.pi*r))**2*2*np.pi*r
E=quad(f,0,a)[0]+quad(f,a,R)[0]
print("E",E,G**2/(4*np.pi)*(np.log(R/a)+0.5))
# Rosenhead-Moore velocity at r=a: G r/(2pi (r^2+a^2)) max
r=np.linspace(1e-3,1,100001);u=r/(r**2+a**2)/(2*np.pi);print("RM max at",r[u.argmax()],u.max(),1/(4*np.pi*a))
# Q1587: tube stretched by factor L: omega x L, radius /sqrt(L)
print(10,1/np.sqrt(10))
# Q1582 horseshoe: midpoint downwash by quadrature, span b=1, legs from y=+-b/2, x=0..inf
b=1.;G=1.
leg=quad(lambda x:G/(4*np.pi)*(b/2)/(x**2+(b/2)**2)**1.5,0,np.inf)[0]
print("w mid",2*leg,G/(np.pi*b))
# elliptic: Gamma0 w=Gamma0/(2b); same lift: Gh=pi G0/4 -> w_h=G0/(4b)
# Q1578 entropy jump across oblique shock gamma 1.4
g=1.4
def ds(M,beta):
    Mn=M*np.sin(beta);p=1+2*g/(g+1)*(Mn**2-1);r=(g+1)*Mn**2/((g-1)*Mn**2+2)
    return np.log(p)-g*np.log(r)  # (s2-s1)/cv with R=cv(g-1): ds/cv=ln(p/r^g)
for be in (35,40,45,60,90):print(be,ds(3,np.radians(be))/(1)*1)
# Q1572 PV: column depth 4000->3000 m (Taylor-Proudman style), f at 45N
f0=2*7.292e-5*np.sin(np.radians(45));print("f",f0)
zeta=lambda h2,h1,z1,f:f*(h2/h1)-f+z1*h2/h1 if False else (z1+f)*h2/h1-f
print("zeta after squash to 3/4 depth",zeta(3000,4000,0,f0),"vs",f0/3)
