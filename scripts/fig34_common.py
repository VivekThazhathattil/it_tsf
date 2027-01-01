"""Tiny numpy MLP (tanh hidden layers, linear output, Adam) and a viscous-Burgers pseudo-spectral solver used by the ch34 scripts."""
import numpy as np
class MLP:
    def __init__(s, sizes, rng):
        s.W = [rng.normal(size=(a, b))*np.sqrt(1/a) for a, b in zip(sizes[:-1], sizes[1:])]; s.b = [np.zeros(b) for b in sizes[1:]]
        s.m = [np.zeros_like(p) for p in s.W+s.b]; s.v = [np.zeros_like(p) for p in s.W+s.b]; s.t = 0
    def fwd(s, X):
        s.h = [X]
        for i, (W, b) in enumerate(zip(s.W, s.b)):
            z = s.h[-1]@W+b; s.h.append(np.tanh(z) if i < len(s.W)-1 else z)
        return s.h[-1]
    def step(s, dy, lr=3e-3):
        gW, gb = [], []; d = dy
        for i in reversed(range(len(s.W))):
            gW.insert(0, s.h[i].T@d); gb.insert(0, d.sum(0))
            if i > 0: d = (d@s.W[i].T)*(1-s.h[i]**2)
        P = s.W+s.b; G = gW+gb; s.t += 1
        for k, (p, g) in enumerate(zip(P, G)):
            s.m[k] = 0.9*s.m[k]+0.1*g; s.v[k] = 0.999*s.v[k]+0.001*g*g
            p -= lr*(s.m[k]/(1-0.9**s.t))/(np.sqrt(s.v[k]/(1-0.999**s.t))+1e-8)
def burgers(u0, nu, T, nsteps):
    """u_t + u u_x = nu u_xx on [0,2pi), periodic, pseudo-spectral with 2/3 dealiasing, RK4 with integrating factor omitted (small dt)."""
    N = u0.shape[-1]; k = np.fft.rfftfreq(N, 1/N); dt = T/nsteps; mask = (k < N/3)
    def rhs(uh): u = np.fft.irfft(uh, N); return -0.5j*k*np.fft.rfft(u*u)*mask-nu*k**2*uh
    uh = np.fft.rfft(u0)
    for _ in range(nsteps):
        k1 = rhs(uh); k2 = rhs(uh+0.5*dt*k1); k3 = rhs(uh+0.5*dt*k2); k4 = rhs(uh+dt*k3); uh = uh+dt/6*(k1+2*k2+2*k3+k4)
    return np.fft.irfft(uh, N)
