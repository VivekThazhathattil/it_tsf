"""Overdamped Brownian particle dragged by a harmonic trap: Jarzynski equality and Crooks relation."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
plt = fs.plt
rng = np.random.default_rng(1)
kT = gam = kap = 1.0; d = 2.0; tau = 4.0; dt = 2e-3; n = int(tau/dt); N = 200000; v = d/tau
x = rng.normal(0, np.sqrt(kT/kap), N); lam = 0.0; W = np.zeros(N)
for i in range(n):
    W += kap*(lam - x)*v*dt                    # dW = (dV/dlam) dlam
    lam += v*dt
    x += -kap*(x-lam)/gam*dt + np.sqrt(2*kT/gam*dt)*rng.normal(size=N)
print('mean W', W.mean(), 'var', W.var(), 'expected', gam*v**2*tau, 2*kT*gam*v**2*tau)
print('Jarzynski <exp(-W)>', np.exp(-W).mean(), 'SE', np.exp(-W).std()/np.sqrt(N))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
b = np.linspace(-5, 7, 61); h, e = np.histogram(W, b, density=True); c = 0.5*(e[1:]+e[:-1])
ax[0].semilogy(c, h, 'ko', ms=3, label='simulation')
mu, s2 = W.mean(), W.var(); ww = np.linspace(-5, 7, 300)
ax[0].semilogy(ww, np.exp(-(ww-mu)**2/(2*s2))/np.sqrt(2*np.pi*s2), 'r-', label='Gaussian')
ax[0].axvline(0, color='b', ls=':', label=r'$\Delta F=0$')
ax[0].set_xlabel(r'work $W/k_BT$'); ax[0].set_ylabel('PDF of $W$'); ax[0].legend(); ax[0].set_ylim(1e-4, 1)
bb = np.linspace(0, 5, 26); hp, _ = np.histogram(W, bb); hm, _ = np.histogram(-W, bb)
cc = 0.5*(bb[1:]+bb[:-1]); ok = (hp > 30) & (hm > 30)
ax[1].plot(cc[ok], np.log(hp[ok]/hm[ok]), 'ko', ms=4, label=r'$\ln[P(W)/P(-W)]$ (simulation)')
ax[1].plot([0, 5], [0, 5], 'r--', label=r'Crooks: $W/k_BT$'); ax[1].set_xlabel(r'$W/k_BT$'); ax[1].set_ylabel('log ratio'); ax[1].legend()
print('frac W<0', (W < 0).mean())
fs.save(fig, 'ch23_jarzynski', params=dict(N=N, d=d, tau=tau, dt=dt))
