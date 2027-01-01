"""LEC-p1 figures: Weierstrass Holder exponent, random beta-model, multifractal gradients, absolute equilibrium of truncated Euler."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
LS = fs.LS
# ---------- Weierstrass: f(x)=sum A^-n cos(2 pi B^(n-1) x), B=2, A=2^(1/3) -> h=ln A/ln B=1/3
B, A, nmax, M = 2, 2 ** (1 / 3), 17, 2 ** 20
x = np.arange(M) / M
f = np.zeros(M)
for n in range(1, nmax + 1): f += A ** (-n) * np.cos(2 * np.pi * B ** (n - 1) * x)
ms = np.arange(0, 17)
S2 = np.array([np.mean((np.roll(f, -2 ** m) - f) ** 2) for m in ms])
S1 = np.array([np.mean(np.abs(np.roll(f, -2 ** m) - f)) for m in ms])
dl = 2.0 ** ms / M
sl2 = np.polyfit(np.log(dl[8:15]), np.log(S2[8:15]), 1)[0]
sl1 = np.polyfit(np.log(dl[8:15]), np.log(S1[8:15]), 1)[0]
print('Weierstrass: slope S2 = %.3f (expect 2h=%.3f), slope S1 = %.3f (expect h=%.3f)' % (sl2, 2 / 3, sl1, 1 / 3))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
sel = slice(0, 2 ** 13)
ax[0].plot(x[sel] * 2 ** 7, f[sel], 'k', lw=0.6); ax[0].set_xlabel(r'$2^{7}x$ (window of width $2^{-7}$)'); ax[0].set_ylabel(r'$f(x)$')
ax[1].loglog(dl, S2, 'ko', ms=4, label=r'$S_2(\delta)$'); ax[1].loglog(dl, S1, 'rs', ms=4, label=r'$S_1(\delta)$')
ax[1].loglog(dl, S2[11] * (dl / dl[11]) ** (2 / 3), 'k--', lw=1, label=r'slope $2h=2/3$')
ax[1].loglog(dl, S1[11] * (dl / dl[11]) ** (1 / 3), 'r-.', lw=1, label=r'slope $h=1/3$')
ax[1].set_xlabel(r'lag $\delta$'); ax[1].set_ylabel(r'$S_2=\langle|\Delta f|^2\rangle,\ S_1=\langle|\Delta f|\rangle$'); ax[1].legend(loc='lower right')
for a, t in zip(ax, 'ab'): a.text(0.02, 0.92, '(%s)' % t, transform=a.transAxes)
fig.tight_layout(); fs.save(fig, 'ch29_lec_weierstrass', params=dict(A=A, B=B, nmax=nmax, M=M, slope_S2=sl2, slope_S1=sl1))
# ---------- random beta-model
xx = 7 / 8
def Dh(h):
    y = 3 * h; return 3 + (y - 1) * (1 + np.log2((1 - y) / (1 - xx))) + y * np.log2(xx / y)
def zeta(p): return p / 3 - np.log2(xx + (1 - xx) * 2 ** ((p - 3) / 3))
hs = np.linspace(1e-9, 1 / 3 - 1e-12, 200001); Dv = Dh(hs)
h0 = hs[np.argmin(np.abs(Dv))]; print('D(h)=0 at h=%.4f; D(1/3)=%.4f; max D=%.4f at h=%.4f' % (h0, 3 + np.log2(xx), Dv.max(), hs[Dv.argmax()]))
ps = np.linspace(0, 10, 101); zleg = np.array([np.min(hs * p + 3 - Dv) for p in ps])
print('max |Legendre - closed form| = %.2e' % np.max(np.abs(zleg - zeta(ps))))
for p in (2, 3, 4, 6, 8): print('p=%d zeta_beta=%.4f K41=%.4f K62(mu=.25)=%.4f' % (p, zeta(p), p / 3, p / 3 + 0.25 / 18 * p * (3 - p)))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
hp = hs[Dv > -0.5]
ax[0].plot(hp, Dh(hp), 'k', label=r'$D(h)$, random $\beta$-model'); ax[0].plot(hp, 2 + 3 * hp, 'r--', label=r'$2+3h$ (tangent, $\zeta_3=1$)')
ax[0].plot([1 / 3], [3 + np.log2(xx)], 'bo', ms=5, label=r'K41 point $h=1/3$'); ax[0].axhline(3, color='k', lw=0.5, ls=':')
ax[0].set_xlabel(r'local exponent $h$'); ax[0].set_ylabel(r'dimension $D(h)$'); ax[0].legend(loc='lower right')
ax[1].plot(ps, ps / 3, 'k:', label='K41'); ax[1].plot(ps, ps / 3 + 0.25 / 18 * ps * (3 - ps), 'b-.', label=r'K62, $\mu=0.25$')
ax[1].plot(ps, zeta(ps), 'r-', label=r'random $\beta$, $x=7/8$'); ax[1].plot(ps[::10], zleg[::10], 'ko', ms=4, mfc='none', label='Legendre transform of $D(h)$')
ax[1].set_xlabel(r'order $p$'); ax[1].set_ylabel(r'$\zeta_p$'); ax[1].legend(loc='upper left', fontsize=8)
for a, t in zip(ax, 'ab'): a.text(0.02, 0.92, '(%s)' % t, transform=a.transAxes)
fig.tight_layout(); fs.save(fig, 'ch29_lec_betamodel', params=dict(x=xx))
# ---------- multifractal gradient statistics
hh = hs[(Dv >= 0)]; Dd = Dv[Dv >= 0]
def kap(p): E = (p * (1 - hh) - (3 - Dd)) / (1 + hh); i = E.argmax(); return E[i], hh[i]
for p in (2, 4, 6): print('kappa_%d=%.4f at h=%.4f' % ((p,) + kap(p)))
k2, k4, k6 = kap(2)[0], kap(4)[0], kap(6)[0]
print('flatness exponent F~Re^%.4f; sixth-order hyperflatness exponent %.4f' % (k4 - 2 * k2, k6 - 3 * k2))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
for p, c, l in ((2, 'k', LS[0]), (4, 'r', LS[1]), (6, 'b', LS[2])):
    E = (p * (1 - hh) - (3 - Dd)) / (1 + hh); ax[0].plot(hh, E, color=c, ls=l, label=r'$p=%d$' % p); j = E.argmax(); ax[0].plot(hh[j], E[j], 'o', color=c, ms=4)
ax[0].set_xlabel(r'local exponent $h$'); ax[0].set_ylabel(r'$[p(1-h)-(3-D(h))]/(1+h)$'); ax[0].legend(loc='lower center')
Re = np.logspace(3, 8, 50)
for h, c, l in ((1 / 3, 'k', LS[0]), (0.2, 'r', LS[1]), (0.1, 'b', LS[2])): ax[1].loglog(Re, Re ** (-1 / (1 + h)), color=c, ls=l, label=r'$h=%.2f$' % h)
ax[1].set_xlabel(r'$\mathrm{Re}=UL/\nu$'); ax[1].set_ylabel(r'local dissipation scale $\eta(h)/L$'); ax[1].legend(loc='lower left')
for a, t in zip(ax, 'ab'): a.text(0.02, 0.92, '(%s)' % t, transform=a.transAxes)
fig.tight_layout(); fs.save(fig, 'ch29_lec_gradients', params=dict(x=xx, kappa2=k2, kappa4=k4, kappa6=k6))
# ---------- absolute equilibrium of the truncated Euler equations
rng = np.random.default_rng(7)
Ns = [2, 3, 10, 100]; kurt = []; samp = {}
for N in Ns:
    z = rng.normal(size=(400000, N)); s = z[:, 0] / np.linalg.norm(z, axis=1); X = s * np.sqrt(2.0)   # E=1 -> radius sqrt(2E)
    kurt.append((np.mean(X ** 4) / np.mean(X ** 2) ** 2, 3 * N / (N + 2), np.mean(X ** 2), 2.0 / N)); samp[N] = X
for N, k in zip(Ns, kurt): print('N=%d kurtosis MC %.3f exact %.3f; <X1^2> MC %.4f 2E/N %.4f' % ((N,) + k))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
for N, c, mk in ((3, 'r', 's'), (10, 'b', '^'), (100, 'k', 'o')):
    X = samp[N] / np.sqrt(2.0 / N); hist, ed = np.histogram(X, bins=60, range=(-4, 4), density=True); ax[0].semilogy((ed[1:] + ed[:-1]) / 2, hist, mk, color=c, ms=3, mfc='none', label=r'$N=%d$' % N)
g = np.linspace(-4, 4, 400); ax[0].semilogy(g, np.exp(-g ** 2 / 2) / np.sqrt(2 * np.pi), 'g-', lw=1, label='Gaussian'); ax[0].set_ylim(1e-5, 1); ax[0].legend(loc='lower center')
ax[0].set_xlabel(r'$X_1/\sqrt{\langle X_1^2\rangle}$'); ax[0].set_ylabel('PDF')
KM = 64; k = np.linspace(1, KM, 500); Eeq = k ** 2; Etu = k ** (-5 / 3)
Eeq = Eeq / np.trapezoid(Eeq, k); Etu = Etu / np.trapezoid(Etu, k)
ax[1].loglog(k, Eeq, 'r-', label=r'absolute equilibrium $\propto k^{2}$'); ax[1].loglog(k, Etu, 'k--', label=r'turbulence $\propto k^{-5/3}$')
ax[1].set_xlabel(r'wavenumber $k/k_{\min}$'); ax[1].set_ylabel(r'$E(k)$ at equal total energy'); ax[1].legend(loc='lower left')
for a, t in zip(ax, 'ab'): a.text(0.02, 0.92, '(%s)' % t, transform=a.transAxes)
fig.tight_layout(); fs.save(fig, 'ch29_lec_equilib', params=dict(Ns=Ns, KM=KM))
