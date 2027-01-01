"""ch32 extra figures: Lumley triangle, reverse water-filling for turbulence compression, digital-filter inflow, plus numeric checks."""
import numpy as np, figstyle as fs
from figstyle import plt
from scipy.linalg import solve_continuous_lyapunov, eigvals
rng = np.random.default_rng(5)
# ---------- Lumley triangle ----------
def xieta(a):
    a = np.diag(a) if np.ndim(a) == 1 else a; return np.cbrt(np.trace(a@a@a)/6), np.sqrt(np.trace(a@a)/6)
xi = np.linspace(-1/6, 1/3, 200)
fig, ax = plt.subplots(figsize=(4.6, 3.4))
ax.plot(xi, np.sqrt(1/27 + 2*xi**3), 'k-'); ax.plot(xi[xi >= 0], xi[xi >= 0], 'k-'); ax.plot(xi[xi <= 0], -xi[xi <= 0], 'k-')
pts = {'isotropic': [0, 0, 0], 'allowed': [0.4, -0.1, -0.3], 'violating': [0.7, -0.2, -0.5]}
for (nm, v), c, mk in zip(pts.items(), 'kbr', 'os^'):
    x_, e_ = xieta(np.array(v)); ax.plot(x_, e_, c+mk, mfc='none'); ax.annotate(nm, (x_, e_), textcoords='offset points', xytext=(6, -2), fontsize=7); print(nm, x_, e_)
ax.set_xlabel(r'$\xi=(a_{ij}a_{jk}a_{ki}/6)^{1/3}$'); ax.set_ylabel(r'$\eta=(a_{ij}a_{ij}/6)^{1/2}$'); ax.set_xlim(-0.2, 0.4); ax.set_ylim(0, 0.4)
fs.save(fig, 'ch32_lumley')
# ---------- reverse water-filling ----------
K = 256; k = np.arange(1, K+1); mult = 4*np.pi*k**2; s2 = k**(-11/3.); s2 = s2/np.sum(s2*mult)  # variance per Fourier mode, total =1
def waterfill(Dtot):
    lo, hi = 0, s2.max()
    for _ in range(200):
        th = 0.5*(lo + hi); d = np.sum(mult*np.minimum(th, s2))
        lo, hi = (th, hi) if d < Dtot else (lo, th)
    return th
res = {}
fig, ax = plt.subplots(figsize=(5.2, 3.2)); ax.loglog(k, s2, 'k-', label=r'variance per mode $\propto k^{-11/3}$')
for Dtot, c, ls in [(1e-2, 'r', '--'), (1e-4, 'b', '-.')]:
    th = waterfill(Dtot); bits = np.sum(mult*np.maximum(0.5*np.log2(s2/th), 0)); nm = np.sum(mult[s2 > th]); res[Dtot] = (th, bits, nm)
    ax.axhline(th, color=c, ls=ls, label=f'water level, {100*Dtot:g}% error')
ax.set_xlabel('$k$ (shell index)'); ax.set_ylabel('variance per Fourier mode'); ax.legend(fontsize=7); fs.save(fig, 'ch32_rdwater', params=dict(K=K))
Nmodes = np.sum(mult); print('modes', Nmodes, {d: (v[0], v[1], v[1]/Nmodes, v[2]/Nmodes) for d, v in res.items()})
# ---------- digital-filter inflow ----------
n = 10; M = 400000; kk = np.arange(-3*n, 3*n+1); b = np.exp(-np.pi*kk**2/(2*n**2)); b /= np.sqrt(np.sum(b**2))
w = rng.standard_normal(M + len(b)); u = np.convolve(w, b, 'valid'); u = u[:M]
lags = np.arange(0, 41); rho = np.array([np.mean(u[:M-l]*u[l:]) for l in lags])/np.mean(u*u)
th = np.exp(-np.pi*lags**2/(4*n**2)); print('DF integral scale', np.trapezoid(rho, lags), 'theory', n, 'var', u.var())
fig, ax = plt.subplots(figsize=(5.2, 3.2)); ax.plot(lags, th, 'k-', label=r'theory $\exp(-\pi r^2/4n^2)$'); ax.plot(lags, rho, 'ro', mfc='none', label='filtered white noise'); ax.set_xlabel('lag $r$ (grid points)'); ax.set_ylabel('autocorrelation'); ax.legend()
fs.save(fig, 'ch32_dfilter', params=dict(n=n))
# ---------- checks ----------
f = np.array([4.62, 4.88, 4.95]); r = 2; p = np.log((f[1]-f[0])/(f[2]-f[1]))/np.log(r); fe = f[2] + (f[2]-f[1])/(r**p - 1); gci = 1.25*abs((f[2]-f[1])/f[2])/(r**p - 1)
print('GCI p', p, 'fext', fe, 'GCI', gci)
A = np.diag([-1., -10.]); bb = np.array([[1.], [1.]]); Wc = solve_continuous_lyapunov(A, -bb@bb.T); Wo = solve_continuous_lyapunov(A.T, -bb@bb.T)
print('Wc', Wc, 'Hankel sv', np.sqrt(np.sort(eigvals(Wc@Wo).real)[::-1]))
# SINDy on mean-field cylinder model
s0, beta, om, lam = 0.1, 1.0, 1.0, 10.0
def rhs(a): s = s0 - beta*a[2]; return np.array([s*a[0] - om*a[1], om*a[0] + s*a[1], -lam*(a[2] - a[0]**2 - a[1]**2)])
dt = 0.01; a = np.array([0.05, 0, 0.0]); traj = [a]
for _ in range(6000):
    k1 = rhs(a); k2 = rhs(a + dt/2*k1); k3 = rhs(a + dt/2*k2); k4 = rhs(a + dt*k3); a = a + dt/6*(k1 + 2*k2 + 2*k3 + k4); traj.append(a)
T = np.array(traj); dT = (T[2:] - T[:-2])/(2*dt); Tm = T[1:-1] + 0*rng.standard_normal((len(T)-2, 3))
names = []; cols = []
import itertools
for d in range(0, 4):
    for c_ in itertools.combinations_with_replacement(range(3), d):
        names.append('*'.join(['a%d' % (i+1) for i in c_]) or '1'); cols.append(np.prod([Tm[:, i] for i in c_], axis=0) if c_ else np.ones(len(Tm)))
Th = np.array(cols).T; Xi = np.linalg.lstsq(Th, dT, rcond=None)[0]
for it in range(10):
    small = np.abs(Xi) < 0.05; Xi[small] = 0
    for j in range(3):
        big = ~small[:, j]; Xi[big, j] = np.linalg.lstsq(Th[:, big], dT[:, j], rcond=None)[0]
for j in range(3): print('da%d/dt =' % (j+1), ' '.join(f'{Xi[i, j]:+.3f} {names[i]}' for i in range(len(names)) if Xi[i, j] != 0))
print('final r^2', T[-1, 0]**2 + T[-1, 1]**2, 'a3', T[-1, 2])
print('eig pert', 0.5*np.array([.4, -.1, -.3]) + 0.5*np.array([2/3, -1/3, -1/3]))
