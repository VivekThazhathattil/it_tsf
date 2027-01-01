import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.signal import fftconvolve
lg = np.log2
def wf(n, P):
    n = np.sort(np.asarray(n, float)); 
    for m in range(len(n), 0, -1):
        nu = (P + n[:m].sum()) / m
        if nu > n[m - 1]: return nu, np.maximum(nu - n, 0)
# A jammed bands
n = np.array([2., 4., 40.]); W = 1.0; P = 12.0; nu, p = wf(n, P); C = lg(nu / n[p > 0]).sum()
print('A: nu=%.3f p=%s C=%.4f Mbit/s uniform=%.4f single=%.4f' % (nu, p, C, lg(1 + P / 3 / n).sum(), lg(1 + P / n[0])))
Pn = lambda c: 2 * 2 ** (c / 2) * np.sqrt(2) * 0 + 0
nu_req = np.sqrt(8 * 2 ** 3.5); print('  need nu=%.3f P=%.3f' % (nu_req, 2 * nu_req - 6))
Ps = np.logspace(-1, 2.3, 200); Cw = []; Cu = []; Cs = []
for P_ in Ps: nu_, p_ = wf(n, P_); Cw.append(lg(nu_ / n[p_ > 0]).sum()); Cu.append(lg(1 + P_ / 3 / n).sum()); Cs.append(lg(1 + P_ / n[0]))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.6, 3.3))
a1.semilogx(Ps, Cw, 'k-', label='water-filling'); a1.semilogx(Ps, Cu, 'r--', label='equal split'); a1.semilogx(Ps, Cs, 'b-.', label='best band only'); a1.axvline(12, color='g', ls=':'); a1.axhline(3.5, color='0.5', lw=.8)
a1.set_xlabel('total power $P$ ($\\mu$W)'); a1.set_ylabel('capacity (Mbit/s)'); a1.legend(loc='upper left', fontsize=8)
xs = np.arange(3); a2.bar(xs, n, color='0.75', label='noise power $n_i$'); a2.bar(xs, p, bottom=n, color='c', label='allocated power $P_i$ ($P=12$)'); a2.axhline(nu, color='r', ls='--', label='water level $\\nu=9$')
a2.set_xticks(xs); a2.set_xticklabels(['band 1', 'band 2', 'band 3\n(jammed)']); a2.set_ylabel('power in band ($\\mu$W)'); a2.set_ylim(0, 45); a2.legend(loc='upper left', fontsize=8)
fs.save(fig, 'ch07_more3_jam', params=dict(n=list(n), P=P))
# B successive refinement
for R in range(1, 7): print('B: R=%d D=%.6f rms=%.4f captured=%.4f' % (R, 2.0 ** (-2 * R), 2.0 ** (-R), 1 - 2.0 ** (-2 * R)))
def Dspec(lam, R):
    lo, hi = 1e-30, lam.max()
    for _ in range(200):
        th = np.sqrt(lo * hi); r = np.sum(np.maximum(.5 * lg(lam / th), 0))
        if r > R: lo = th
        else: hi = th
    return np.sum(np.minimum(lam, th))
lam = np.arange(1, 65.) ** (-5 / 3.); lam = lam / lam.sum(); Rs = np.linspace(0, 6, 61)  # bits per sample
fig, ax = plt.subplots(); ax.semilogy(Rs, 2.0 ** (-2 * Rs), 'k-', label='one Gaussian variable'); ax.semilogy(Rs, [Dspec(lam * 64, R * 64) / 64 for R in Rs], 'r--', label='64 modes, $\\lambda_k\\propto k^{-5/3}$')
ax.set_xlabel('rate $R$ (bit per sample)'); ax.set_ylabel('relative distortion $D/\\sigma^2$'); ax.legend(loc='lower left'); fs.save(fig, 'ch07_more3_refine')
for R in (.25, .5, 1, 2, 4): dd_ = Dspec(lam * 64, R * 64) / 64; print('   spec R=%g/sample: D=%.5f captured %.4f' % (R, dd_, 1 - dd_))
# C DNS snapshot
N = 256; kk = np.fft.fftfreq(N, 1 / N).astype(int); k2 = (kk[:, None, None] ** 2 + kk[None, :, None] ** 2 + kk[None, None, :] ** 2)
cnt = np.bincount(k2.ravel().astype(np.int64)); kv = np.sqrt(np.arange(len(cnt)).astype(float)); ok = (cnt > 0) & (kv > 0)
E = lambda k: k ** (-5 / 3.) * np.exp(-k / 10.); lam3 = np.zeros(len(cnt)); lam3[ok] = E(kv[ok]) / (4 * np.pi * kv[ok] ** 2)
cnt = cnt * ok; tot = np.sum(cnt * lam3)
def bits(eps):
    D = eps ** 2 * tot; lo, hi = 1e-40, lam3.max()
    for _ in range(200):
        th = np.sqrt(lo * hi); d = np.sum(cnt * np.minimum(lam3, th))
        if d > D: hi = th
        else: lo = th
    act = (lam3 > th) & ok; return np.sum(cnt[act] * .5 * lg(lam3[act] / th)), cnt[act].sum(), th
print('C: dof=%d (nonzero modes %d)' % (N ** 3, cnt.sum()))
for e in (0.1, 0.01, 0.001):
    b, na, th = bits(e); print('  eps=%g bits/comp=%.4g per point=%.4f active modes=%d (%.4f) MB(3 comps)=%.2f' % (e, b, b / N ** 3, na, na / N ** 3, 3 * b / 8e6))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.6, 3.3)); ks = np.arange(1, 129); sh = np.array([lam3[(np.round(kv) == q) & ok].mean() for q in ks])
a1.loglog(ks, sh, 'k-', label='variance per mode $\\lambda(k)$')
for i, e in enumerate((0.1, 0.01, 0.001)): a1.axhline(bits(e)[2], color='rbg'[i], ls=LS[i + 1], label='level $\\theta$, $\\varepsilon=%g$' % e)
a1.set_xlabel('wavenumber $k$ (grid units)'); a1.set_ylabel('variance per mode (arb.)'); a1.legend(loc='upper right', fontsize=8); a1.set_ylim(1e-16, 1e0)
es = np.logspace(-3, -0.5, 25); a2.semilogx(es, [bits(e)[0] / N ** 3 for e in es], 'k-', label='reverse water-filling'); a2.semilogx(es, 2.047 - np.log2(np.sqrt(12) * es), 'r--', label='independent values, $h-\\log_2\\Delta$')
a2.set_xlabel('relative rms error $\\varepsilon$'); a2.set_ylabel('bits per grid point and component'); a2.legend(loc='upper right', fontsize=8); fs.save(fig, 'ch07_more3_dns', params=dict(N=N))
# D link budget
c = 3e8; f = 2.4e9; lam_w = c / f; d = 200.; W = 1e6; fspl = 20 * np.log10(4 * np.pi * d / lam_w); prx = 20 - fspl; nz = -174 + 6 + 60; snr = prx - nz; C = W * lg(1 + 10 ** (snr / 10)) / 1e6
print('D: lam=%.4f fspl=%.2f prx=%.2f noise=%.1f snr=%.2f dB C=%.3f Mbit/s' % (lam_w, fspl, prx, nz, snr, C))
need = 2 ** 3.84 - 1; nd = 10 * np.log10(need); print('  need snr=%.3f = %.2f dB margin=%.2f ratio=%.2f range=%.0f m; Eb/N0=%.3f=%.2f dB' % (need, nd, snr - nd, 10 ** ((snr - nd) / 20), d * 10 ** ((snr - nd) / 20), need / 3.84, 10 * np.log10(need / 3.84)))
G = 9.8; Cg = W * lg(1 + 10 ** ((snr - G) / 10)) / 1e6; print('  gap: C=%.3f' % Cg)
pl1 = 20 * np.log10(4 * np.pi / lam_w); snr3 = 20 - (pl1 + 30 * np.log10(d)) - nz; print('  n=3: pl1=%.2f snr=%.2f C=%.3f range=%.0f' % (pl1, snr3, W * lg(1 + 10 ** (snr3 / 10)) / 1e6, 10 ** ((20 - pl1 - nz - nd) / 30)))
dd = np.logspace(1, 4, 200); s_f = 20 - 20 * np.log10(4 * np.pi * dd / lam_w) - nz; s_3 = 20 - pl1 - 30 * np.log10(dd) - nz
fig, ax = plt.subplots(); ax.loglog(dd, W * lg(1 + 10 ** (s_f / 10)) / 1e6, 'k-', label='free space (exponent 2)'); ax.loglog(dd, W * lg(1 + 10 ** (s_3 / 10)) / 1e6, 'r--', label='path-loss exponent 3')
ax.loglog(dd, W * lg(1 + 10 ** ((s_3 - G) / 10)) / 1e6, 'b-.', label='exponent 3, with $9.8$ dB gap'); ax.axhline(3.84, color='g', ls=':', label='required $3.84$ Mbit/s')
ax.set_xlabel('distance $d$ (m)'); ax.set_ylabel('data rate (Mbit/s)'); ax.set_ylim(.1, 40); ax.legend(loc='lower left', fontsize=8); fs.save(fig, 'ch07_more3_link', params=dict(f=f, W=W))
# E gaussian hardest source
def mi(noise, snr, m=2 ** 15):
    P = 1.0; L = 14; x = np.linspace(-L, L, m); dx = x[1] - x[0]; sw = np.sqrt(1 / snr)
    f_x = {'u': lambda t: (abs(t) <= np.sqrt(3)) / (2 * np.sqrt(3)), 'l': lambda t: np.exp(-np.sqrt(2) * abs(t)) / np.sqrt(2)}[noise](x)
    f_w = np.exp(-x ** 2 / (2 * sw ** 2)) / np.sqrt(2 * np.pi * sw ** 2); fy = np.maximum(fftconvolve(f_x, f_w, mode='same') * dx, 1e-300)
    hy = -np.sum(fy * lg(fy)) * dx; return hy - .5 * lg(2 * np.pi * np.e * sw ** 2)
Dv = np.logspace(-2.5, -0.3, 30); sn = 1 / Dv - 1; hu = lg(2 * np.sqrt(3)); hl = lg(2 * np.e / np.sqrt(2))
fig, ax = plt.subplots(); ax.semilogx(Dv, .5 * lg(1 / Dv), 'k-', label='Gaussian source: $R(D)$')
ax.semilogx(Dv, [mi('u', s) for s in sn], 'r--', label='uniform: upper bound (Gaussian test channel)'); ax.semilogx(Dv, np.maximum(hu - .5 * lg(2 * np.pi * np.e * Dv), 0), 'b-.', label='uniform: Shannon lower bound')
ax.semilogx(Dv, [mi('l', s) for s in sn], 'c:', label='Laplace: upper bound (Gaussian test channel)'); ax.set_xlabel('distortion $D$ (unit-variance source)'); ax.set_ylabel('rate (bit per sample)'); ax.legend(loc='upper right', fontsize=8)
fs.save(fig, 'ch07_more3_hardest')
for D in (.25, .1, .01): s = 1 / D - 1; print('E: D=%g gauss=%.4f unif up=%.4f SLB=%.4f lap up=%.4f' % (D, .5 * lg(1 / D), mi('u', s), hu - .5 * lg(2 * np.pi * np.e * D), mi('l', s)))
