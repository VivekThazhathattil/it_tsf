import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm, laplace
lg = np.log2
# A two sensors
sx2, sz2 = 1.0, 0.25
def Ij(rn): return .5 * lg(1 + sx2 * 2 / (sz2 * (1 + rn)))
print('A: I1=%.4f I12(ind)=%.4f I(Y1;Y2)=%.4f incr=%.4f' % (.5 * lg(1 + sx2 / sz2), Ij(0), -.5 * lg(1 - (sx2 / (sx2 + sz2)) ** 2), Ij(0) - .5 * lg(1 + sx2 / sz2)))
for r in (-.9, -.5, 0, .5, .9, 1.0): print('  rho_n=%.1f I=%.4f' % (r, Ij(r)))
# check by direct covariance
def Ichk(rn):
    S = sz2 * np.array([[1, rn], [rn, 1]]); Cy = sx2 * np.ones((2, 2)) + S; return .5 * lg(np.linalg.det(Cy) / np.linalg.det(S))
print('  direct check', Ichk(.5), Ichk(-.5))
rr = np.linspace(-.95, .99, 300); fig, ax = plt.subplots(); ax.plot(rr, Ij(rr), 'k-', label='two sensors'); ax.axhline(.5 * lg(1 + sx2 / sz2), color='r', ls='--', label='one sensor')
ax.axvline(0, color='g', ls=':', lw=1); ax.set_xlabel('noise correlation coefficient $\\rho_n$'); ax.set_ylabel(r'$\mathrm{I}(X;Y_1,Y_2)$ (bit)'); ax.legend(loc='upper right'); fs.save(fig, 'ch06_more3_twosensors', params=dict(sx2=sx2, sz2=sz2))
# B snapshot storage
def Hq(dist, D):  # entropy of uniformly quantised unit-variance variable, step D
    edges = np.arange(-60 * 1.0, 60.0, D); 
    if dist == 'g': cdf = norm.cdf(edges)
    else: cdf = laplace.cdf(edges, scale=1 / np.sqrt(2))
    p = np.diff(cdf); p = p[p > 1e-300]; return -np.sum(p * lg(p))
hg = .5 * lg(2 * np.pi * np.e); hl = lg(2 * np.e / np.sqrt(2)); eps = np.logspace(-3, -0.5, 40); D = np.sqrt(12) * eps
fig, ax = plt.subplots(); ax.semilogx(eps, [Hq('g', d) for d in D], 'k-', label='Gaussian, exact'); ax.semilogx(eps, hg - lg(D), 'r--', label='Gaussian, $h-\\log_{2}\\,\\Delta$')
ax.semilogx(eps, [Hq('l', d) for d in D], 'b-.', label='Laplace, exact'); ax.semilogx(eps, hl - lg(D), 'c:', label='Laplace, $h-\\log_{2}\\,\\Delta$')
ax.set_xlabel('target rms error $\\varepsilon$ (fraction of the rms of the data)'); ax.set_ylabel('bits per value (entropy-coded)'); ax.legend(loc='upper right'); fs.save(fig, 'ch06_more3_snapshot')
print('B: hg=%.4f hl=%.4f' % (hg, hl))
for e in (0.1, 0.01, 0.001): d = np.sqrt(12) * e; print('  eps=%g D=%.5f Hq_g=%.4f approx=%.4f Hq_l=%.4f approx=%.4f levels in +-4: %.1f' % (e, d, Hq('g', d), hg - lg(d), Hq('l', d), hl - lg(d), 8 / d))
nv = 3 * 256 ** 3; print('  values %d: bytes@6.90 bit %.1f MB; 8 bit %.1f MB; f32 %.1f MB; f64 %.1f MB' % (nv, nv * 6.90 / 8e6, nv / 1e6, nv * 4 / 1e6, nv * 8 / 1e6))
# C lagged MI
tau = np.linspace(0.01, 4, 400)
def Iof(rho): return -.5 * lg(1 - rho ** 2)
fig, ax = plt.subplots(); ax.semilogy(tau, Iof(np.exp(-tau)), 'k-', label=r'$\rho=\mathrm{e}^{-\tau/T}$'); ax.semilogy(tau, Iof(np.exp(-tau ** 2)), 'r--', label=r'$\rho=\mathrm{e}^{-(\tau/T)^2}$')
ax.axhline(0.01, color='g', ls=':', label='$0.01$ bit'); ax.set_xlabel('time lag $\\tau/T$'); ax.set_ylabel(r'$\mathrm{I}(u(t);u(t+\tau))$ (bit)'); ax.set_ylim(1e-4, 5); ax.legend(loc='lower left'); fs.save(fig, 'ch06_more3_lagmi')
for t in (.1, .5, 1, 2, 3): print('C: tau/T=%.1f rho=%.4f I=%.4f  gauss-shaped I=%.4f' % (t, np.exp(-t), Iof(np.exp(-t)), Iof(np.exp(-t * t))))
r01 = np.sqrt(1 - 2 ** (-2 * .01)); print('  I<0.01 at rho<%.4f tau=%.3fT ; gauss shape tau=%.3fT' % (r01, -np.log(r01), np.sqrt(-np.log(r01))))
print('  innovation at dt=0.1T: h(u)=%.4f saved %.4f -> %.4f' % (hg, Iof(np.exp(-.1)), hg - Iof(np.exp(-.1))))
# D negative h
sx, sz = 1.0, 0.1; hx = .5 * lg(2 * np.pi * np.e * sx ** 2); hz = .5 * lg(2 * np.pi * np.e * sz ** 2); hy = .5 * lg(2 * np.pi * np.e * (sx ** 2 + sz ** 2)); I = hy - hz
pv = sx ** 2 * sz ** 2 / (sx ** 2 + sz ** 2); hxy = .5 * lg(2 * np.pi * np.e * pv); print('D: hx=%.4f hz=%.4f hy=%.4f I=%.4f hxy=%.4f hx-I=%.4f 2^I=%.3f 2^hxy=%.4f 2^hx=%.4f' % (hx, hz, hy, I, hxy, hx - I, 2 ** I, 2 ** hxy, 2 ** hx))
# E 6 dB
sdb = np.linspace(-10, 40, 251); s = 10 ** (sdb / 10); fig, ax = plt.subplots()
ax.plot(sdb, .5 * lg(1 + s), 'k-', label=r'$\frac{1}{2}\log_2(1+\mathrm{SNR})$'); ax.plot(sdb, np.maximum(sdb / 6.0206, 0), 'r--', label='high-SNR line $\\mathrm{SNR}_{\\rm dB}/6.02$'); ax.plot(sdb, s / (2 * np.log(2)), 'b-.', label=r'low-SNR line $\mathrm{SNR}/(2\ln2)$')
ax.set_ylim(0, 7); ax.set_xlabel('SNR (dB)'); ax.set_ylabel('capacity (bit per real use)'); ax.legend(loc='lower right'); fs.save(fig, 'ch06_more3_sixdb')
for b in (1, 2, 3, 4, 6, 8, 10, 12): print('E: R=%d SNR=%.0f = %.2f dB; ADC 6.02b+1.76=%.2f' % (b, 2 ** (2 * b) - 1, 10 * np.log10(2 ** (2 * b) - 1), 6.02 * b + 1.76))
for sn in (.1, 1, 10, 100): print('  slope snr=%g: %.4f bit/dB' % (sn, np.log(10) / 10 / (2 * np.log(2)) * sn / (1 + sn)))
print('  C(20)=%.3f C(30)=%.3f' % (.5 * lg(101), .5 * lg(1001)))
