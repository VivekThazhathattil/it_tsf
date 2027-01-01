"""Model turbulence spectrum (Pope 2000, Eq. 6.246 with C=1.5, beta=5.2, c_eta=0.40, c_L=6.78; constants quoted from memory) and isotropic one-dimensional spectrum."""
import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid
def Ek(k, eps, nu, L, C=1.5, beta=5.2, ceta=0.40, cL=6.78):
    eta = (nu**3/eps)**0.25; fL = (k*L/np.sqrt((k*L)**2+cL))**(5/3+2); fe = np.exp(-beta*(((k*eta)**4+ceta**4)**0.25-ceta))
    return C*eps**(2/3)*k**(-5/3)*fL*fe
def E11(k1, eps, nu, L, nk=4000):
    k = np.geomspace(k1.min(), 3e5/ ((nu**3/eps)**0.25*1e4)*1e4, nk)   # up to very high wavenumber
    E = Ek(k, eps, nu, L)/k; out = np.empty(k1.size)
    for i, a in enumerate(k1):
        m = k >= a; kk = k[m]; out[i] = trapezoid(E[m]*(1-a**2/kk**2), kk)
    return out
