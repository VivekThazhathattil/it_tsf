import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm
from scipy.integrate import quad
lg = np.log2
rng = np.random.default_rng(3)
# ---- A I-MMSE
xs, ws = np.polynomial.hermite_e.hermegauss(120); ws = ws / ws.sum()
def mmse_b(s): return 1 - np.sum(ws * np.tanh(s + np.sqrt(s) * xs) ** 2)
def I_b(s): return s - np.sum(ws * np.log(np.cosh(s + np.sqrt(s) * xs)))  # nats
sn = np.linspace(1e-4, 12, 300)
mb = np.array([mmse_b(s) for s in sn]); Ib = np.array([I_b(s) for s in sn])
Iint = np.concatenate(([0], np.cumsum(.5 * (mb[1:] + mb[:-1]) / 2 * np.diff(sn))))  # int 1/2 mmse
print('A: max |I_direct - int 1/2 mmse| =', np.max(abs((Ib - Ib[0]) - Iint)))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.6, 3.3))
a1.plot(sn, .5 * np.log(1 + sn), 'k-', label='Gaussian input'); a1.plot(sn, Ib, 'r--', label=r'binary input $\pm1$')
a1.set_xlabel(r'$\mathrm{snr}=P/\sigma^2$'); a1.set_ylabel(r'$I(\mathrm{snr})$ (nat)'); a1.legend(loc='lower right')
a2.plot(sn, 1 / (1 + sn), 'k-', label='Gaussian input'); a2.plot(sn, mb, 'r--', label=r'binary input $\pm1$')
a2.set_xlabel(r'$\mathrm{snr}=P/\sigma^2$'); a2.set_ylabel(r'$\mathrm{mmse}(\mathrm{snr})$ (in units of $P$)'); a2.legend(loc='upper right')
fig.subplots_adjust(wspace=0.35); fs.save(fig, 'ch06_more2_immse')
for s in (1., 4.): print(' snr=%g: I_G=%.4f mmse_G=%.4f I_b=%.4f mmse_b=%.4f' % (s, .5 * np.log(1 + s), 1 / (1 + s), I_b(s), mmse_b(s)))
# ---- B linear map / ellipse
su, sv, rho = 1.0, 0.5, -0.45; K = np.array([[su ** 2, rho * su * sv], [rho * su * sv, sv ** 2]])
L = np.linalg.cholesky(K); Z = (L @ rng.standard_normal((2, 1500)))
lam, V = np.linalg.eigh(K); print('B: det K=%.4f eig=%s h=%.4f h_indep=%.4f dI=%.4f  angle=%.1f deg' % (np.linalg.det(K), lam, .5 * lg((2 * np.pi * np.e) ** 2 * np.linalg.det(K)), lg(2 * np.pi * np.e * su * sv), -.5 * lg(1 - rho ** 2), np.degrees(np.arctan2(V[1, 1], V[0, 1]))))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.0, 3.4))
a1.plot(Z[0], Z[1], 'k.', ms=2, alpha=.5); th = np.linspace(0, 2 * np.pi, 200)
for i, m in enumerate((1, 2)): e = L @ np.vstack((m * np.cos(th), m * np.sin(th))); a1.plot(e[0], e[1], color='r', ls=LS[i], lw=1.2)
for j in range(2): a1.plot([0, np.sqrt(lam[j]) * V[0, j] * 2], [0, np.sqrt(lam[j]) * V[1, j] * 2], 'b-', lw=1.6)
a1.set_xlabel(r"$u'$ (m/s)"); a1.set_ylabel(r"$v'$ (m/s)"); a1.set_aspect('equal'); a1.set_xlim(-3.5, 3.5); a1.set_ylim(-2, 2)
W = np.diag(lam ** -.5) @ V.T @ Z; a2.plot(W[0], W[1], 'k.', ms=2, alpha=.5)
for i, m in enumerate((1, 2)): a2.plot(m * np.cos(th), m * np.sin(th), 'r', ls=LS[i], lw=1.2)
a2.set_xlabel('whitened coordinate 1'); a2.set_ylabel('whitened coordinate 2'); a2.set_aspect('equal'); a2.set_xlim(-3.5, 3.5); a2.set_ylim(-3.5, 3.5)
fig.subplots_adjust(wspace=0.35); fs.save(fig, 'ch06_more2_ellipse', params=dict(su=su, sv=sv, rho=rho))
# ---- C units
sc = np.logspace(-3, 3, 100)  # unit scale: value in m/s x scale
sg = 0.5; hG = .5 * lg(2 * np.pi * np.e * (sg * sc) ** 2); hU = lg(np.sqrt(12) * sg * sc); rho2 = 0.6
fig, ax = plt.subplots(); ax.semilogx(sc, hG, 'k-', label='$h$, Gaussian'); ax.semilogx(sc, hU, 'r--', label='$h$, uniform (same variance)')
ax.semilogx(sc, hG - hU, 'b-.', label=r'$D(f\|\mathrm{Gauss})=h_G-h_U$'); ax.semilogx(sc, np.full_like(sc, -.5 * lg(1 - rho2 ** 2)), 'g:', label=r'$I(u;v)$, $\rho=0.6$')
ax.axvline(1, color='0.7', lw=.8); ax.axvline(100, color='0.7', lw=.8)
ax.set_xlabel('numerical value of the velocity per m/s\n(1: m/s, 100: cm/s, 1000: mm/s)'); ax.set_ylabel('bit'); ax.legend(loc='upper left', fontsize=8)
fs.save(fig, 'ch06_more2_units', params=dict(sigma=sg))
print('C: h_G(m/s)=%.4f h_G(cm/s)=%.4f diff=%.4f  Gauss-unif=%.4f' % (.5 * lg(2 * np.pi * np.e * sg ** 2), .5 * lg(2 * np.pi * np.e * (100 * sg) ** 2), lg(100), .5 * lg(2 * np.pi * np.e / 12)))
# ---- D de Bruijn
x = np.linspace(-14, 14, 8001); dx = x[1] - x[0]; Dc = 1.0
f0 = .5 * norm.pdf(x, -1.5, .5) + .5 * norm.pdf(x, 1.5, .5)
k = np.fft.fftfreq(x.size, dx) * 2 * np.pi; F0 = np.fft.fft(f0)
def ft(t): return np.real(np.fft.ifft(F0 * np.exp(-Dc * k ** 2 * t)))
def hJ(f):
    fp = np.gradient(f, dx); m = f > 1e-12 * f.max(); h = -np.sum(f[m] * np.log(f[m])) * dx; return h, np.sum(fp[m] ** 2 / f[m]) * dx
ts = np.linspace(0, 3, 121); H = []; J = []; Hg = []
for t in ts:
    f = ft(t); h, j = hJ(f); H.append(h); J.append(j); var = np.sum(x ** 2 * f) * dx; Hg.append(.5 * np.log(2 * np.pi * np.e * var))
H, J, Hg = map(np.array, (H, J, Hg)); dH = np.gradient(H, ts)
print('D: max rel err dh/dt vs D*J (t>0.1):', np.max(abs(dH[3:-2] - Dc * J[3:-2]) / (Dc * J[3:-2])), ' h(0)=%.4f gap(0)=%.4f gap(3)=%.5f' % (H[0], Hg[0] - H[0], Hg[-1] - H[-1]))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.6, 3.3))
a1.plot(ts, H, 'k-', label='$h(f_t)$'); a1.plot(ts, Hg, 'r--', label='Gaussian with the same variance'); a1.set_xlabel('time $t$ (diffusivity $D=1$)'); a1.set_ylabel('nat'); a1.legend(loc='lower right')
a2.plot(ts[1:], dH[1:], 'k-', label=r'$\mathrm{d}h/\mathrm{d}t$ (numerical)'); a2.plot(ts[1:], Dc * J[1:], 'r--', label='$D\\,J(f_t)$'); a2.set_xlabel('time $t$'); a2.set_ylabel('nat per unit time'); a2.legend(loc='upper right')
fig.subplots_adjust(wspace=0.35); fs.save(fig, 'ch06_more2_bruijn', params=dict(D=Dc))
# ---- E data assimilation
n = np.arange(0, 41); fig, ax = plt.subplots(); sb2, so2 = 1.0, 0.25
for i, c in enumerate((0, 0.2, 0.5)):
    I = .5 * lg(1 + sb2 * n / (so2 * (1 + np.maximum(n - 1, 0) * c))); ax.plot(n, I, color='krb'[i], ls=LS[i], label='noise correlation $c=%g$' % c)
    if i < 3: print('E: c=%g n=1 %.3f n=4 %.3f n=16 %.3f n=40 %.3f limit %.3f' % (c, *[.5 * lg(1 + sb2 * m / (so2 * (1 + (m - 1) * c))) for m in (1, 4, 16, 40)], .5 * lg(1 + sb2 / (so2 * c)) if c else np.inf))
ax.set_xlabel('number of probes $n$'); ax.set_ylabel('information gain (bit)'); ax.legend(loc='lower right')
fs.save(fig, 'ch06_more2_assim', params=dict(sb2=sb2, so2=so2))
