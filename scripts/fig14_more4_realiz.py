"""ch14 more4: tau=bar(u^2)-bar(u)^2 is a local variance (>=0) for positive kernels but can be negative for a sharp spectral cutoff."""
from figstyle import *
N = 4096; x = 2*np.pi*np.arange(N)/N; k = np.fft.fftfreq(N, 1/N); rng = np.random.default_rng(5)
amp = np.where(k != 0, np.abs(k)**(-5/6)*(np.abs(k) < 800), 0.); uh = amp*np.exp(2j*np.pi*rng.random(N)); uh = (uh+np.conj(uh[(-np.arange(N)) % N]))/2
u = np.fft.ifft(uh).real; u *= 1/u.std(); uh = np.fft.fft(u)
def tau(G): ub = np.fft.ifft(G*uh).real; return np.fft.ifft(G*np.fft.fft(u*u)).real-ub**2
def filt(D, kind):
    if kind == 'sharp': return (np.abs(k) <= np.pi/D).astype(float)
    if kind == 'gauss': return np.exp(-k**2*D**2/24)
    return np.sinc(k*D/(2*np.pi))
Ds = np.logspace(-2.2, -0.3, 25); out = {}
for kind in ('sharp', 'gauss', 'box'):
    out[kind] = np.array([(np.mean(tau(filt(D, kind)) < -1e-12), tau(filt(D, kind)).min(), np.mean(tau(filt(D, kind)))) for D in Ds])
D0 = 0.05
for kind in ('sharp', 'gauss', 'box'):
    t = tau(filt(D0, kind)); print(kind, 'Delta=0.05: mean tau %.4f, min tau %.4f, fraction negative %.3f' % (t.mean(), t.min(), np.mean(t < -1e-12)))
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3)); m = (x > 1.0) & (x < 1.8)
ax[0].plot(x[m], tau(filt(D0, 'gauss'))[m], 'k-', label='Gaussian'); ax[0].plot(x[m], tau(filt(D0, 'sharp'))[m], 'r--', label='sharp spectral cutoff'); ax[0].axhline(0, color='0.5', lw=0.7)
ax[0].set_xlabel('$x$ (m)'); ax[0].set_ylabel(r'$\tau=\overline{u^2}-\overline{u}^2$ (m$^2$/s$^2$)'); ax[0].set_ylim(-0.17, 0.25); ax[0].legend(loc='upper right', ncol=2, fontsize=8)
ax[1].semilogx(Ds, out['sharp'][:, 0], 'r--', label='sharp cutoff'); ax[1].semilogx(Ds, out['gauss'][:, 0], 'k-', label='Gaussian'); ax[1].semilogx(Ds, out['box'][:, 0], 'b-.', label='box')
ax[1].set_xlabel(r'filter width $\Delta$ (m)'); ax[1].set_ylabel(r'fraction of $x$ with $\tau<0$'); ax[1].legend(loc='center right')
fig.tight_layout(); save(fig, 'ch14_more4_realiz', params=dict(N=N, spectrum='k^-5/3 random phases'))
