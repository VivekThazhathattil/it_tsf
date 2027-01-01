"""Inflow time series from digital filters: Gaussian filter versus filter designed from a von Karman-type target PSD (ch15 more3)."""
from figstyle import *
from scipy.signal import welch
from scipy.special import gamma
rng = np.random.default_rng(11); dt = 2e-5; TI = 1e-3; n = int(TI/dt); N = 2**21
J = np.sqrt(np.pi)/2*gamma(1/3)/gamma(5/6); f0 = 1/(4*TI*J)
Starget = lambda f: 4*TI/(1+(f/f0)**2)**(5/6)                 # one-sided PSD, unit variance
r = rng.standard_normal(N+1)
def fir(b, rr): K = len(b)//2; return np.convolve(rr, b, mode='valid')
def gauss_filter(K): kk = np.arange(-K, K+1); b = np.exp(-np.pi*kk**2/(2*n**2)); return b/np.sqrt((b**2).sum())
def design(K):                         # zero-phase FIR from sqrt of target PSD on the FFT grid
    M = 2**16; f = np.fft.rfftfreq(M, dt); H = np.sqrt(Starget(f)); b = np.fft.irfft(H, n=M); b = np.roll(b, M//2)[M//2-K:M//2+K+1]
    b = b*np.hanning(2*K+3)[1:-1] ; return b/np.sqrt((b**2).sum())
if __name__ == '__main__':
    print('n', n, 'f0', f0, 'fs', 1/dt)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4)); fr = np.logspace(0.5, np.log10(0.5/dt), 400)
    ax[0].loglog(fr, Starget(fr), 'k-', label='target'); res = {}
    for name, b, c, ls in (('Gaussian $K=3n$', gauss_filter(3*n), 'r', '--'), ('designed $K=2n$', design(2*n), 'b', '-.'), ('designed $K=8n$', design(8*n), 'g', ':')):
        u = fir(b, r[:N]); u /= u.std(); f, P = welch(u, fs=1/dt, nperseg=2**13); m = (f > 5) & (f < 0.4/dt)
        ac = np.correlate(u[:2**17]-u[:2**17].mean(), u[:2**17]-u[:2**17].mean(), 'full')[2**17-1:]/np.sum((u[:2**17])**2); Tint = np.sum(ac[:np.argmax(ac < 0)])*dt
        err = np.abs(10*np.log10(P[m]/Starget(f[m]))); res[name] = (err.mean(), Tint)
        for fq in (118.9, 1189., 11890.): i = np.argmin(abs(f-fq)); print(name, 'f=%.0f ratio %.3f' % (fq, P[i]/Starget(f[i])), end='; ')
        print('mean |dB error| %.2f' % err.mean(), 'T_int %.3g ms' % (Tint*1e3), 'taps', len(b))
        ax[0].loglog(f[1:], P[1:], color=c, ls=ls, lw=1, label=name)
    ax[0].set_xlabel('frequency $f$ (Hz)'); ax[0].set_ylabel('one-sided PSD (s)'); ax[0].legend(loc='lower left', fontsize=7); ax[0].set_ylim(1e-12, 1)
    ks = np.arange(0, 8*n+1); ax[1].plot(ks/n, gauss_filter(8*n)[8*n:]/gauss_filter(8*n)[8*n], 'r--', label='Gaussian'); bd = design(8*n); ax[1].plot(ks/n, bd[8*n:]/bd[8*n], 'g:', label='designed'); ax[1].set_xlabel('tap index / $n_L$'); ax[1].set_ylabel('filter coefficient $b_k/b_0$'); ax[1].legend(loc='upper right'); ax[1].set_yscale('symlog', linthresh=1e-3)
    save(fig, 'ch15_more3_inflow', params=dict(dt=dt, TI=TI, N=N))
