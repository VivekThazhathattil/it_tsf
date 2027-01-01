"""Sabra shell model: energy conservation check, spectrum, and transfer entropy between shell amplitudes."""
from fig23_common import *
N = 18; lamb = 2.0; k = lamb**np.arange(N); nu = 1e-6; eps_ = 0.5; a, b, c = 1.0, -eps_, (1-eps_)
def rhs(u, f, visc=True):
    up = np.zeros((N+4,)+u.shape[1:], complex); up[2:-2] = u    # u_n, n=-1..N+2 zero padded
    un = lambda j: up[j+2]
    out = np.zeros_like(u)
    for n in range(N):
        t = a*k[min(n+1, N-1)]*np.conj(un(n+1))*un(n+2) + b*k[n]*np.conj(un(n-1))*un(n+1) + c*k[max(n-1, 0)]*un(n-1)*un(n-2)
        out[n] = 1j*t
    return out - (nu*k**2)[(slice(None),)+(None,)*(u.ndim-1)]*u*visc + f
# energy conservation check (inviscid, unforced)
rg = np.random.default_rng(0); u = (rg.normal(size=N)+1j*rg.normal(size=N))*k**(-1/3)*0.1; E0 = (abs(u)**2).sum()
g = lambda u: rhs(u, 0, False); dt = 1e-4
for i in range(2000):
    k1 = g(u); k2 = g(u+dt/2*k1); k3 = g(u+dt/2*k2); k4 = g(u+dt*k3); u = u+dt/6*(k1+2*k2+2*k3+k4)
print('energy drift', (abs(u)**2).sum()/E0-1)
# forced-dissipative run, M independent copies in parallel
M = 64; f = np.zeros((N, M), complex); f[0] = 5e-3*(1+1j)
u = np.zeros((N, M), complex); u[:6] = (rg.normal(size=(6, M))+1j*rg.normal(size=(6, M)))*0.1*k[:6, None]**(-1/3)
# integrating factor RK4
dt = 5e-4; E = np.exp(-(nu*k**2*dt/2))[:, None]; E2 = E*E
def nl(u): return rhs(u, f, False)
def step(u):
    k1 = nl(u); k2 = nl(E*(u+dt/2*k1)); k3 = nl(E*u+dt/2*k2); k4 = nl(E2*u+dt*E*k3)
    return E2*u+dt/6*(E2*k1+2*E*(k2+k3)+k4)
for i in range(60000): u = step(u)            # spin-up: 30 time units
print('spun up', np.abs(u).mean(1)[:6], flush=True)
ns = 1000; stride = 40; S = np.empty((ns, N, M), np.float32); Eacc = np.zeros(N)
for j in range(ns):
    for i in range(stride): u = step(u)
    S[j] = np.log(np.abs(u)+1e-30); Eacc += (abs(u)**2).mean(1)
Eacc /= ns; np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scratch_sabra_S.npy'), S)
print('dt_sample', stride*dt, 'u_n rms', np.sqrt(Eacc), flush=True)
