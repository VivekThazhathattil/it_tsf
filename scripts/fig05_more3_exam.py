import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.signal import fftconvolve
lg = np.log2
# A two-hop
s1 = 10.0; s2 = 2.0; saf = s1 * s2 / (s1 + s2 + 1); print('A: saf=%.4f C_AF=%.4f C1=%.4f C2=%.4f' % (saf, .5 * lg(1 + saf), .5 * lg(1 + s1), .5 * lg(1 + s2)))
sdb = np.linspace(-10, 30, 201); s2v = 10 ** (sdb / 10); af = .5 * lg(1 + s1 * s2v / (s1 + s2v + 1)); df = .5 * lg(1 + np.minimum(s1, s2v))
fig, ax = plt.subplots(); ax.plot(sdb, df, 'r--', label='decode-and-forward'); ax.plot(sdb, af, 'k-', label='amplify-and-forward'); ax.plot(sdb, .5 * lg(1 + s2v), 'b-.', label='second hop alone')
ax.axhline(.5 * lg(1 + s1), color='g', ls=':', label='first hop alone'); ax.set_xlabel('second-hop SNR (dB)'); ax.set_ylabel('end-to-end capacity (bit per use)'); ax.legend(loc='upper left')
fs.save(fig, 'ch05_more3_twohop', params=dict(s1=s1))
for d in (0, 3, 10, 20): j = np.argmin(abs(sdb - d)); print(' s2=%d dB AF=%.4f DF=%.4f' % (d, af[j], df[j]))
# B ensemble
N = np.arange(1, 65); fig, ax = plt.subplots()
for i, g in enumerate((0.1, 1, 10)): ax.semilogx(N, .5 * lg(1 + N * g), color='krb'[i], ls=LS[i], label=r'$\gamma=%g$' % g)
ax.set_xlabel('number of independent looks $N$'); ax.set_ylabel(r'$\mathrm{I}(X;Y_1,\dots,Y_N)$ (bit)'); ax.legend(loc='upper left'); fs.save(fig, 'ch05_more3_looks', params=dict(gamma=[.1, 1, 10]))
for n in (1, 2, 4, 16, 64): print('B: N=%d I=%.4f mmse=%.4f incr=%.4f' % (n, .5 * lg(1 + n), 1 / (1 + n), .5 * lg((1 + n) / n) if n > 1 else .5))
# C energy per bit
R = np.linspace(0.02, 5, 400); eb = (2 ** (2 * R) - 1) / (2 * R)
fig, ax = plt.subplots(); ax.plot(2 * R, 10 * np.log10(eb), 'k-', label='$E_b/N_0$ required'); ax.axhline(10 * np.log10(np.log(2)), color='r', ls='--', label='limit $-1.59$ dB')
ax.set_xlabel('spectral efficiency $\\eta=2R$ (bit/s/Hz)'); ax.set_ylabel('$E_b/N_0$ (dB)'); ax.legend(loc='upper left'); fs.save(fig, 'ch05_more3_ebn0')
print('C: limit %.4f dB' % (10 * np.log10(np.log(2))))
for r in (0.05, .1, .5, 1, 2, 4): v = (2 ** (2 * r) - 1) / (2 * r); print(' R=%.2f eta=%.2f Eb/N0=%.4f = %.3f dB' % (r, 2 * r, v, 10 * np.log10(v)))
k = 1e6; N0 = 4e-20; G = 1e-10
for r in (0.1, 4): v = (2 ** (2 * r) - 1) / (2 * r); print(' R=%.1f: Etx=%.3e J, time=%.4f s at W=1MHz' % (r, k * v * N0 / G, k / r / (2e6)))
# D PIV information
n = 64; kx = np.fft.fftfreq(n, 1 / n); KX, KY = np.meshgrid(kx, kx); K = np.hypot(KX, KY)
def info(k0, sig_s, sig_n, p=11 / 6.):
    lam = (1 + (K / k0) ** 2) ** (-p); lam = lam / lam.mean() * sig_s ** 2; I = .5 * lg(1 + lam / sig_n ** 2); return I.sum(), n * n * .5 * lg(1 + sig_s ** 2 / sig_n ** 2), (lam > sig_n ** 2).sum(), lam
tot, ind, nm, lam = info(4, 2.0, 0.1); print('D: total/comp=%.0f bit, independent=%.0f bit, modes above noise=%d of %d; both comps: %.0f vs %.0f; per vector %.2f vs %.2f' % (tot, ind, nm, n * n, 2 * tot, 2 * ind, 2 * tot / n ** 2, 2 * ind / n ** 2))
for sn in (0.05, 0.1, 0.2, 0.5): t, i2, m2, _ = info(4, 2.0, sn); print('  sig_n=%.2f total/comp=%.0f indep=%.0f modes=%d' % (sn, t, i2, m2))
fig, ax = plt.subplots(); kk = np.arange(1, 33); sh = [lam[(K >= q - .5) & (K < q + .5)].mean() for q in kk]
ax.loglog(kk, sh, 'k-', label='signal variance per mode $\\lambda_k$'); ax.axhline(0.1 ** 2, color='r', ls='--', label='noise variance $\\sigma_n^2$')
ax.set_xlabel('wavenumber $k$ (cycles per window)'); ax.set_ylabel('variance per Fourier mode (px$^2$)'); ax.legend(loc='lower left'); fs.save(fig, 'ch05_more3_piv', params=dict(k0=4, sig_s=2, sig_n=.1))
# E worst noise: MI with Gaussian input for various noises of unit variance; GMI nearest-neighbour
def mi(noise, snr, L=14, m=2 ** 15):
    P = snr; L = 8 + 7 * np.sqrt(P); x = np.linspace(-L, L, m); dx = x[1] - x[0]
    fz = {'gauss': lambda t: np.exp(-t ** 2 / 2) / np.sqrt(2 * np.pi), 'unif': lambda t: (abs(t) <= np.sqrt(3)) / (2 * np.sqrt(3)), 'lap': lambda t: np.exp(-np.sqrt(2) * abs(t)) / np.sqrt(2)}[noise](x)
    fx = np.exp(-x ** 2 / (2 * P)) / np.sqrt(2 * np.pi * P); fy = fftconvolve(fx, fz, mode='same') * dx; fy = np.maximum(fy, 1e-300)
    hy = -np.sum(fy * lg(fy)) * dx; hz = -np.sum(np.maximum(fz, 1e-300) * lg(np.maximum(fz, 1e-300))) * dx; return hy - hz
sn = np.linspace(0, 24, 25); snl = 10 ** (sn / 10); fig, ax = plt.subplots(); gm = .5 * lg(1 + snl)
for i, (nm_, lab) in enumerate((('unif', 'uniform noise'), ('lap', 'Laplace noise'))): ax.plot(sn, [mi(nm_, s) - .5 * lg(1 + s) for s in snl], color='rb'[i], ls=LS[i + 1], label=lab + ': MI minus Gaussian-noise value')
ax.axhline(0, color='k', label='Gaussian noise (and nearest-neighbour decoding): 0'); ax.set_xlabel('SNR (dB)'); ax.set_ylabel('excess over $\\frac{1}{2}\\log_2(1+\\mathrm{SNR})$ (bit)'); ax.set_ylim(-0.05, 0.5); ax.legend(loc='upper center', fontsize=8)
fs.save(fig, 'ch05_more3_worstnoise')
for s in (1, 10, 100): print('E: snr=%d unif %.4f lap %.4f gauss %.4f vs %.4f' % (s, mi('unif', s), mi('lap', s), mi('gauss', s), .5 * lg(1 + s)))
# GMI check
P, s2 = 3.0, 1.0; f = lambda s: -s * s2 + s * (P + s2) / (1 + 2 * s * P) + .5 * np.log(1 + 2 * s * P); ss = np.linspace(.01, 3, 3000); print(' GMI at s=1/2: %.4f nat; sup %.4f at s=%.3f; 0.5ln(1+P)=%.4f' % (f(.5), f(ss).max(), ss[f(ss).argmax()], .5 * np.log(1 + P)))
