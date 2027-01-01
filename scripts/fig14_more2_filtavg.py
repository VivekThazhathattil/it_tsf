"""Filtering is not Reynolds averaging: double filtering, filtered residual (ch14 more2)."""
from figstyle import *
rng = np.random.default_rng(14)
N = 4096; x = 2*np.pi*np.arange(N)/N; k = np.fft.fftfreq(N, 1/N)
amp = np.zeros(N); kk = np.abs(k); m = (kk >= 1) & (kk <= 600); amp[m] = kk[m]**(-5/6)   # |u_k|^2 ~ k^{-5/3}
uh = amp*np.exp(2j*np.pi*rng.random(N)); uh = np.where(k < 0, np.conj(uh[(-np.arange(N)) % N]), uh); uh[0] = 0
u = np.fft.ifft(uh).real*N; u /= u.std()
Delta = 0.4
G = lambda D: np.exp(-(D*k)**2/24)       # Gaussian, variance D^2/12
filt = lambda f, D: np.fft.ifft(np.fft.fft(f)*G(D)).real
ub = filt(u, Delta); ubb = filt(ub, Delta); up = u-ub; upb = filt(up, Delta)
r = lambda f: np.sqrt(np.mean(f**2))
print('rms u', r(u), 'rms ub', r(ub), 'rms(ubb-ub)', r(ubb-ub), 'rms up', r(up), 'rms filt(up)', r(upb), 'ratio', r(upb)/r(up), 'rms ubb', r(ubb))
print('width of Gaussian filtered twice:', Delta*np.sqrt(2))
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.0))
sl = (x > 2.0) & (x < 3.6)
ax[0].plot(x[sl], u[sl], 'k', lw=0.6, label='$u$'); ax[0].plot(x[sl], ub[sl], 'r--', label=r'$\overline{u}$'); ax[0].plot(x[sl], ubb[sl], 'b-.', label=r'$\overline{\overline{u}}$')
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$u$'); ax[0].legend(fontsize=8, ncol=3, loc='upper center')
ax[1].plot(x[sl], up[sl], 'k', lw=0.6, label="$u'$"); ax[1].plot(x[sl], upb[sl], 'r--', label=r"$\overline{u'}$"); ax[1].set_xlabel('$x$'); ax[1].set_ylabel('$u$'); ax[1].legend(fontsize=8, loc='upper center', ncol=2); ax[1].set_ylim(-3, 4)
kp = np.linspace(0, 12/Delta, 300)
ax[2].plot(kp*Delta, np.exp(-(Delta*kp)**2/24), 'r--', label=r'$\widehat G$ (width $\Delta$)')
ax[2].plot(kp*Delta, np.exp(-(Delta*kp)**2/12), 'b-.', label=r'$\widehat G^2$ (width $\sqrt{2}\Delta$)')
ax[2].plot(kp*Delta, 1-np.exp(-(Delta*kp)**2/24), 'k', label=r'$1-\widehat G$ (for $u^\prime$)'); ax[2].set_xlabel(r'$k\Delta$'); ax[2].set_ylabel('transfer function'); ax[2].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch14_more2_filtavg', params=dict(Delta=Delta, N=N))
