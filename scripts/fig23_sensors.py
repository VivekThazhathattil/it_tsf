"""Sparse sensor placement by QR column pivoting of a low-rank basis vs random sensors."""
from fig23_common import *
from scipy.linalg import qr
from numpy.polynomial.hermite import hermval
from math import factorial, pi
x = np.linspace(-6, 6, 400); r = 6
Phi = np.stack([hermval(x, [0]*j+[1])*np.exp(-x**2/2)/np.sqrt(2**j*factorial(j)*np.sqrt(pi)) for j in range(r)], 1)   # r localised smooth modes
_, _, piv = qr(Phi.T, pivoting=True); sens = piv[:r]
print('QR sensors at x =', np.round(np.sort(x[sens]), 2))
rng = np.random.default_rng(0)
def err(idx, noise=0.01, T=2000):
    a = rng.normal(size=(r, T))*np.array([1, .9, .8, .7, .6, .5])[:, None]; U = Phi@a; y = U[idx]+noise*rng.normal(size=(len(idx), T))
    ah = np.linalg.lstsq(Phi[idx], y, rcond=None)[0]; return np.linalg.norm(Phi@ah-U)/np.linalg.norm(U), np.linalg.cond(Phi[idx])
eq = err(sens); print('QR rel. error', eq)
er = [err(rng.choice(len(x), r, replace=False)) for _ in range(300)]; er = np.array(er)
print('random median err', np.median(er[:, 0]), 'cond median', np.median(er[:, 1]), '90th pct err', np.percentile(er[:, 0], 90))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for j in range(r): ax[0].plot(x, Phi[:, j], color=['k', 'r', 'b', 'c', 'm', 'g'][j], ls=fs.LS[j % 6], lw=1.0)
ax[0].plot(x[sens], np.zeros(r), 'k^', ms=7, mfc='y'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel(r'basis modes $\phi_j(x)$ and QR sensors ($\blacktriangle$)')
ax[1].hist(er[:, 0], bins=np.logspace(-2.3, 6, 40), color='0.6'); ax[1].set_xscale('log'); ax[1].axvline(eq[0], color='r', ls='--', label='QR-pivot sensors: %.3f' % eq[0])
ax[1].set_xlabel('relative reconstruction error'); ax[1].set_ylabel('number of random placements (of 300)'); ax[1].legend(fontsize=8)
fs.save(fig, 'ch23_sensors', params=dict(r=r, noise=0.01))
