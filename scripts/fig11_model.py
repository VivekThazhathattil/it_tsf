import numpy as np
from scipy.integrate import cumulative_trapezoid as ct
def chan(Rt, kap=0.41, A=26.):
    """Mixing-length (van Driest + Nikuradse outer cap) channel model: returns y+, U+, dU+/dy+, nu_t+."""
    yp = np.concatenate([np.linspace(0, 5, 2000, endpoint=False), np.geomspace(5, Rt, 40000)])
    t = 1 - yp/Rt
    l = np.minimum(kap*yp*(1-np.exp(-yp/A)), Rt*(0.14-0.08*t**2-0.06*t**4))
    G = 2*t/(1+np.sqrt(1+4*l**2*t))
    return yp, ct(G, yp, initial=0), G, l**2*G
