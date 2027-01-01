"""ch30 more: (5) spanwise two-point correlation of streaks from a synthetic random-phase field with band-limited spectrum."""
from figstyle import *
rng = np.random.default_rng(11)
L = 2000.0; N = 4096; z = np.arange(N)*L/N; k = 2*np.pi*np.fft.rfftfreq(N, L/N)[1:]; k0 = 2*np.pi/100
def field(s):
    # spectrum E(k) ~ (1/k) exp(-ln^2(k/k0)/(2 s^2)): premultiplied spectrum has a lognormal peak at lambda=100
    E = np.exp(-np.log(k/k0)**2/(2*s**2))/k; amp = np.sqrt(E); ph = rng.uniform(0, 2*np.pi, k.size)
    c = np.zeros(N//2+1, complex); c[1:] = amp*np.exp(1j*ph)*np.sqrt(N); return np.fft.irfft(c, N), E
def Rtheory(dz, s):
    E = np.exp(-np.log(k/k0)**2/(2*s**2))/k; return np.trapz(E[None, :]*np.cos(dz[:, None]*k[None, :]), k, axis=1)/np.trapz(E, k)
dz = np.linspace(0, 300, 600)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
u, _ = field(0.35); u = u/u.std(); ax[0].plot(z[z < 600], u[z < 600], 'k-'); ax[0].set_xlabel(r'$z^+$'); ax[0].set_ylabel(r"$u'/\sigma_u$ (synthetic)")
for s, c, ls in [(0.2, 'k', '-'), (0.35, 'r', '--'), (0.6, 'b', '-.'), (1.0, 'm', ':')]:
    R = Rtheory(dz, s); i = np.argmin(R); ax[1].plot(dz, R, c+ls, label=r'$s=%.2f$' % s); print('s', s, 'min at', dz[i], 'value', R[i], 'zero crossing', dz[np.argmax(R < 0)])
ax[1].axhline(0, color='gray', lw=0.6); ax[1].axvline(50, color='gray', lw=0.6, ls=':'); ax[1].set_xlabel(r'$\Delta z^+$'); ax[1].set_ylabel(r'$R_{uu}(\Delta z)$'); ax[1].legend(fontsize=8, title='log-width of peak', title_fontsize=8)
fig.tight_layout(); save(fig, 'ch30_more_corr', params=dict(lambda0=100, widths=[0.2, 0.35, 0.6, 1.0], seed=11))
# check numerically with one realisation ensemble
Rn = np.zeros(N//2); nr = 200
for _ in range(nr):
    f, _ = field(0.35); F = np.fft.rfft(f); r = np.fft.irfft(abs(F)**2)[:N//2]; Rn += r/r[0]/nr
print('ensemble min at', z[np.argmin(Rn[:int(300/(L/N))])], Rn[:int(300/(L/N))].min())
