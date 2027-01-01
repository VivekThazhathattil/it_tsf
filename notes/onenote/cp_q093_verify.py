import numpy as np
from scipy.integrate import quad
# Q1889: Pope model spectrum, L=k^1.5/eps, check normalisation and energy/dissipation above cutoff
C,cL,p0,beta,ceta=1.5,6.78,2.0,5.2,0.40
eps=1.0; L=1.0; nu=1.0*(L**(4/3)*eps**(1/3))/1e5  # Re_L=k^.5 L/nu ~ 1e5-ish
def E(k):
    eta=(nu**3/eps)**0.25
    fL=(k*L/np.sqrt((k*L)**2+cL))**(5/3+p0)
    feta=np.exp(-beta*(((k*eta)**4+ceta**4)**0.25-ceta))
    return C*eps**(2/3)*k**(-5/3)*fL*feta
lg=np.logspace(-4,6,400001)
def I(f,a=0.0):
    m=lg>=a; k=lg[m]; return np.trapz(f(k)*k,np.log(k))  # integral over log k
kk=I(E)
print('k from spectrum',kk,' k^1.5/eps=L ->',kk**1.5/eps)
Lreal=kk**1.5/eps; print('L/L_def',Lreal/L)
eta=(nu**3/eps)**0.25
for r in (0.1,0.01):
    kc=np.pi/(r*Lreal)
    es=I(E,kc)/kk
    ds=I(lambda k:2*nu*k*k*E(k),kc)/eps
    print('Delta/L',r,'energy above cutoff',es,'dissipation above cutoff',ds)
for r in (0.1,0.01,0.001): print('(l/L)^(2/3)',r,r**(2/3))
# Q1890: operators
def ops(g):
    S=0.5*(g+g.T); g2=g@g; Sd=0.5*(g2+g2.T)-np.trace(g2)/3*np.eye(3)
    smag=np.sqrt(2*np.sum(S*S)); a=np.sum(Sd*Sd); b=np.sum(S*S)
    wale=a**1.5/(b**2.5+a**1.25) if (a+b)>0 else 0
    return smag,wale
sh=np.zeros((3,3));sh[0,1]=1
rot=np.array([[0,-1,0],[1,0,0],[0,0,0.]]);st=np.diag([1,-1,0.])
for n,g in (('shear',sh),('rotation',rot),('strain',st)): print(n,ops(g))
# Q1893
kh=np.pi/2; print('central2 k_mod/k at 4 pts/wavelength',np.sin(kh)/kh)
for ppw in (4,8,16): kh=2*np.pi/ppw; print(ppw,np.sin(kh)/kh)
u,h,S=1.0,0.01,100.; nun=u*h/2; nut=(0.17*h)**2*S; print('nu_num upwind',nun,'nu_t',nut,'ratio',nun/nut)
print('aspect-10 filter',10**(1/3))
# Q1894
y=np.linspace(-60,60,400001); Uc=2.0;b=1.0
M=np.trapz((Uc/np.cosh(y/b)**2)**2,y); print('M/(Uc^2 b)',M/(Uc**2*b),4/3)
import sympy as sp
M_,x,rho,c=sp.symbols('M x rho c',positive=True); Uc_=sp.sqrt(M_/x); print(sp.simplify(Uc_**2*c*x/M_), 'entrainment Q ~',sp.simplify(Uc_*c*x))
