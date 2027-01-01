import numpy as np
from scipy.integrate import trapezoid as tz
def pope(kap,eps,nu,L,C=1.5,cL=6.78,p0=2,beta=5.2,ceta=0.40):
    eta=(nu**3/eps)**.25
    fL=(kap*L/np.sqrt((kap*L)**2+cL))**(5/3+p0)
    fe=np.exp(-beta*(((kap*eta)**4+ceta**4)**.25-ceta))
    return C*eps**(2/3)*kap**(-5/3)*fL*fe
def model(ReL,eps=1.0,L=1.0,n=4000):
    k=(eps*L)**(2/3);nu=k**2/(eps*ReL);eta=(nu**3/eps)**.25
    kap=np.logspace(np.log10(1e-3/L),np.log10(5/eta*3),n+1)[1:]
    return kap,pope(kap,eps,nu,L),nu,eta
