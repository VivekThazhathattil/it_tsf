"""Lamb-Oseen vortex: velocity and vorticity; Taylor-Green vortex energy decay check."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
G, nu = 1e-3, 1e-6; r = np.linspace(1e-6, 12e-3, 600)
fig, axs = plt.subplots(1, 2, figsize=(8, 3.1))
for t, c, ls in zip([1, 10, 100], 'krb', LS):
    ut = G/(2*np.pi*r)*(1-np.exp(-r**2/(4*nu*t))); om = G/(4*np.pi*nu*t)*np.exp(-r**2/(4*nu*t))
    axs[0].plot(r*1e3, ut, c, ls=ls, label=f'$t={t}$ s'); axs[1].plot(r*1e3, om, c, ls=ls)
axs[0].plot(r*1e3, G/(2*np.pi*r), 'g:', label='potential vortex'); axs[0].set_ylim(0, 0.08)
axs[0].set_xlabel('$r$ (mm)'); axs[0].set_ylabel('$u_\\theta$ (m/s)'); axs[0].legend()
axs[1].set_xlabel('$r$ (mm)'); axs[1].set_ylabel('$\\omega$ (1/s)'); axs[1].set_yscale('log'); axs[1].set_ylim(1e-2, 2e2)
fs.save(fig, 'ch24_lamboseen', params=dict(Gamma=G, nu=nu))
# Taylor-Green: u=(sin x cos y, -cos x sin y) F(t), F=exp(-2 nu t): numerically verify dE/dt=-eps
n = 128; xg = np.linspace(0, 2*np.pi, n, endpoint=False); X, Y = np.meshgrid(xg, xg, indexing='ij'); nu = 0.05
def fields(t):
    F = np.exp(-2*nu*t); return np.sin(X)*np.cos(Y)*F, -np.cos(X)*np.sin(Y)*F
k = np.fft.fftfreq(n, 1/n); KX, KY = np.meshgrid(k, k, indexing='ij')
def dx(f, K): return np.real(np.fft.ifft2(1j*K*np.fft.fft2(f)))
t = np.linspace(0, 20, 200); KE = []; EP = []
for tt in t:
    u, v = fields(tt); KE.append(0.5*np.mean(u**2+v**2))
    sxx, syy, sxy = dx(u, KX), dx(v, KY), 0.5*(dx(u, KY)+dx(v, KX)); EP.append(2*nu*np.mean(sxx**2+syy**2+2*sxy**2))
KE, EP = np.array(KE), np.array(EP); dKE = np.gradient(KE, t)
print('max |dE/dt+eps|/eps0', np.max(np.abs(dKE+EP))/EP[0], 'KE0', KE[0])
fig, axs = plt.subplots(1, 2, figsize=(8, 3.1))
axs[0].contour(X, Y, 2*np.sin(X)*np.sin(Y), 12, colors='k', linewidths=.6)
u0,v0=fields(0); axs[0].quiver(X[::8, ::8], Y[::8, ::8], u0[::8, ::8], v0[::8, ::8], color='r'); axs[0].set_aspect('equal'); axs[0].set_xlabel('$x$'); axs[0].set_ylabel('$y$')
axs[1].plot(t, KE/KE[0], 'k', label='$E(t)/E(0)$'); axs[1].plot(t, EP/EP[0], 'r--', label='$\\varepsilon(t)/\\varepsilon(0)$')
axs[1].plot(t[::12], -dKE[::12]/EP[0], 'bo', mfc='none', label='$-\\mathrm{d}E/\\mathrm{d}t$ (finite diff.)')
axs[1].set_xlabel('$t$'); axs[1].set_ylabel('normalised'); axs[1].legend(); axs[1].set_yscale('log')
fs.save(fig, 'ch24_taylorgreen', params=dict(nu=nu, n=n))
