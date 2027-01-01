"""Ch28 more: steepening of a finite-amplitude sound wave into a shock (characteristics of the simple-wave/Burgers equation) and breaking distance."""
from figstyle import *
from scipy.optimize import brentq
g = 1.4; c0 = 343.; rho0 = 1.2
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.0)); x = np.linspace(-np.pi, np.pi, 801)
def u_of(x, t):
    if t <= 1: x0 = np.array([brentq(lambda s: s+t*np.sin(s)-xx, -np.pi-1e-9 if t < 1 else -np.pi, np.pi+1e-9) for xx in x])
    else:
        xs = np.arccos(-1/t); x0 = np.array([brentq(lambda s: s+t*np.sin(s)-xx, -xs, xs) if abs(xx) < xs+t*np.sin(xs) else np.nan for xx in x])
    return x0
for t, ls, c in [(0, '-', 'k'), (0.5, '--', 'r'), (1.0, '-.', 'b'), (1.5, ':', 'c')]:
    x0 = u_of(x, t) if t > 0 else x.copy(); u = np.sin(x0)
    if t > 1: u = np.where(np.abs(x) <= np.pi, u, np.nan)
    ax[0].plot(x/np.pi, u, ls, color=c, label=fr'$t/t_b={t}$')
ax[0].plot([1, 1], [-0.7, 0.7], 'c:', lw=0.8); ax[0].set_xlabel(r'$x/\pi$ (frame moving at $c_0$)'); ax[0].set_ylabel(r'$u/u_0$'); ax[0].set_ylim(-1.1, 1.7); ax[0].legend(fontsize=7, loc='upper left', ncol=2)
k_ = lambda f: 2*np.pi*f/c0
SPL = np.linspace(100, 150, 100); pp = 20e-6*10**(SPL/20)*np.sqrt(2); up = pp/(rho0*c0)
for f, ls, c in [(100, '-', 'k'), (1000, '--', 'r'), (10000, '-.', 'b')]:
    xb = 2*c0/((g+1)*up*k_(f)); ax[1].semilogy(SPL, xb, ls, color=c, label=f'{f} Hz')
ax[1].set_xlabel(r'sound pressure level (dB re 20 $\mu$Pa)'); ax[1].set_ylabel(r'breaking distance $x_b$ (m)'); ax[1].legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch28_more_shockform', params=dict(gamma=g, c0=c0, rho0=rho0))
print(2*c0/((g+1)*0.1*k_(1000)), 0.1*rho0*c0)
