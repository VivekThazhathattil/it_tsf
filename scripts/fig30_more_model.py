"""Mixing-length model of fully developed channel flow (shared by the fig30_more_* scripts): total stress balance
(1+nu_t+) dU+/dy+ = 1-y/h with nu_t+ = l+^2 dU+/dy+, l = kappa*y*(1-exp(-y+/26)) capped smoothly at 0.09 h."""
import numpy as np
from scipy.integrate import cumulative_trapezoid as ct, trapezoid
def channel(Ret, kap=0.41, A=26., lam=0.09, n=6000):
    yp = np.concatenate([np.linspace(0, 5, 300, endpoint=False), np.geomspace(5, Ret, n)]); eta = yp/Ret
    l = kap*yp*(1-np.exp(-yp/A)); l = l/np.sqrt(1+(l/(lam*Ret))**2)
    l2 = np.maximum(l**2, 1e-30); S = (-1+np.sqrt(1+4*l2*(1-eta)))/(2*l2); S[0] = 1.0
    nut = l**2*S; U = ct(S, yp, initial=0)
    return dict(yp=yp, eta=eta, l=l, S=S, nut=nut, U=U, Uc=U[-1], Ub=trapezoid(U, eta), Ret=Ret)
def musker(y): return 5.424*np.arctan((2*y-8.15)/16.7)+np.log10((y+10.6)**9.6/(y**2-8.15*y+86)**2)-3.52
