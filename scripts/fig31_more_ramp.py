"""ch31 more: (2) ramp-cliff scalar structures and the skewness of the scalar derivative."""
from figstyle import *
from scipy.ndimage import gaussian_filter1d
from scipy.stats import skew
rng = np.random.default_rng(2)
def rampcliff(n, mean_period=400, q=0.1, sm=3):
    th = np.zeros(n); i = 0; val = 0.0
    while i < n:
        T = int(rng.uniform(0.5, 1.5)*mean_period); nr = max(int((1-q)*T), 2); nc = max(int(q*T), 1)
        a = rng.uniform(0.5, 1.5); th[i:i+nr] = val+a*np.linspace(0, 1, nr, endpoint=False)[:max(0, min(nr, n-i))]; i += nr
        v2 = val+a; th[i:i+nc] = np.linspace(v2, val, nc, endpoint=False)[:max(0, min(nc, n-i))]; i += nc
    return gaussian_filter1d(th, sm)
n = 200000; qs = np.array([0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7])
sk = []; sk_th = (2*qs-1)/np.sqrt(qs*(1-qs))
for q in qs:
    th = rampcliff(n, 400, q, 2); d = np.diff(th); sk.append(skew(d))
    print(q, skew(d), (2*q-1)/np.sqrt(q*(1-q)))
th = rampcliff(n, 400, 0.1, 3); d = np.diff(th)
fig, ax = plt.subplots(1, 3, figsize=(8.4, 2.8))
x = np.arange(1500); ax[0].plot(x, th[x], 'k-'); ax[0].set_xlabel('time (samples)'); ax[0].set_ylabel(r'$\theta$ (arb.)')
ax[1].semilogy(*np.histogram(d/d.std(), bins=80, range=(-8, 8), density=True)[1][:-1:1, None].T, 'k-') if False else None
h, e = np.histogram(d/d.std(), bins=80, range=(-10, 6), density=True); c = 0.5*(e[1:]+e[:-1]); ok = h > 0
ax[1].semilogy(c[ok], h[ok], 'ko', ms=3, label='ramp-cliff'); ax[1].semilogy(c, np.exp(-c**2/2)/np.sqrt(2*np.pi), 'r--', label='Gaussian'); ax[1].set_ylim(1e-6, 2)
ax[1].set_xlabel(r'$\partial\theta/\partial t$ normalised by its rms'); ax[1].set_ylabel('PDF'); ax[1].legend(fontsize=8, loc='upper left')
ax[2].plot(qs, sk_th, 'k-', label=r'sharp: $(2q-1)/\sqrt{q(1-q)}$'); ax[2].plot(qs, sk, 'rs--', ms=4, label='smoothed (numerical)')
ax[2].axhline(0, color='gray', lw=0.6); ax[2].set_xlabel(r'cliff fraction $q$'); ax[2].set_ylabel('derivative skewness'); ax[2].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch31_more_ramp', params=dict(q_pdf=0.1, qs=list(qs), smoothing=[2, 3], seed=2))
print('skew q=0.1 sm=3', skew(d))
