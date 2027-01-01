"""OP6: heavy ball with fixed eta=0.019 on f=(theta1^2+100 theta2^2)/2: (a) loss vs iteration for several alpha; (b) rate rho(alpha), theory (roots) and measured."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
lam = np.array([1., 100.]); eta = 0.019
rho = lambda a: max(abs(np.roots([1, -(1 + a - eta * l), a])).max() for l in lam)
def sim(a, n=1500):
    th = np.array([10., 1.]); vel = np.zeros(2); F = []
    for _ in range(n): vel = a * vel - eta * lam * th; th = th + vel; F.append(0.5 * (lam * th * th).sum())
    return np.array(F) / 100
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
for a, c, ls in [(0, 'k', '-'), (0.5, 'r', '--'), (0.744, 'b', '-.'), (0.9, 'c', ':'), (0.98, 'm', (0, (5, 1, 1, 1, 1, 1)))]:
    F = sim(a); ax[0].semilogy(F, c=c, ls=ls, label=rf'$\alpha={a}$')
ax[0].set_ylim(1e-9, 3); ax[0].set_xlim(0, 700); ax[0].set_xlabel('iteration $k$'); ax[0].set_ylabel(r'$f/f_0$'); ax[0].legend(loc='upper right', ncol=2)
ax[0].text(0.03, 0.04, '(a)', transform=ax[0].transAxes)
al = np.linspace(0, 0.99, 200); ax[1].plot(al, [rho(a) for a in al], 'k-', label='roots of characteristic polynomial')
ax[1].plot(al, np.sqrt(al), 'r--', lw=1, label=r'$\sqrt{\alpha}$')
am = np.array([0.2, 0.5, 0.744, 0.9, 0.98]); rm = []
for a in am: F = sim(a, 3000); rm.append((F[800] / F[600]) ** (1 / 400) if F[800] > 1e-250 else np.nan)
ax[1].plot(am, rm, 'bo', ms=4, label='simulation')
ax[1].set_xlabel(r'$\alpha$'); ax[1].set_ylabel(r'rate $\rho$ per iteration'); ax[1].legend(loc='lower left'); ax[1].set_ylim(0.75, 1.01)
ax[1].text(0.9, 0.04, '(b)', transform=ax[1].transAxes)
fs.save(fig, 'ch34_op_alpha', source_data=['simulated'], params=dict(eta=eta, lam=list(lam)))
