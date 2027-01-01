"""Figures and checked numbers for batch rp1 (convergence in probability, consistency, mean ergodicity, Cauchy-Schwarz)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(7)
# A: Exp(n) tail, slide-literal (mean n) vs rate n (mean 1/n)
eps = 0.1; n = np.arange(1, 301)
fig, ax = plt.subplots()
ax.plot(n, np.exp(-n * eps), 'k-', label=r'rate $n$ (mean $1/n$): $e^{-n\epsilon}$')
ax.plot(n, np.exp(-eps / n), 'r--', label=r'mean $n$: $e^{-\epsilon/n}$')
for nn in (10, 100):
    xs = rng.exponential(1 / nn, 10**6); xm = rng.exponential(nn, 10**6)
    print('A n=%d MC rate-n %.4f (th %.4f)  mean-n %.4f (th %.4f)' % (nn, (xs > eps).mean(), np.exp(-nn * eps), (xm > eps).mean(), np.exp(-eps / nn)))
    ax.plot([nn], [(xs > eps).mean()], 'ko', mfc='none'); ax.plot([nn], [(xm > eps).mean()], 'rs', mfc='none')
ax.set_xscale('log'); ax.set_xlabel('$n$'); ax.set_ylabel(r'$\mathbb{P}(X_n>\epsilon)$, $\epsilon=0.1$'); ax.set_ylim(-0.03, 1.05); ax.legend(loc='center left')
fs.save(fig, 'ch20_rp_expconv', params=dict(eps=eps)); plt.close(fig)
# B: sample variance consistency, Gaussian
ns = [10, 30, 100, 300, 1000, 3000]; R = 4000; e2 = 0.2; ps = []; pu = []
for m in ns:
    x = rng.standard_normal((R, m)); s = x.var(axis=1)
    ps.append((abs(s - 1) > e2).mean()); pu.append((abs(s * m / (m - 1) - 1) > e2).mean())
print('B ns', ns, '\n S*2', ps, '\n S2', pu)
fig, ax = plt.subplots()
ax.plot(ns, ps, 'ko-', label=r'$S^{\star2}$ (divisor $n$)'); ax.plot(ns, pu, 'rs--', mfc='none', label=r'$S^{2}$ (divisor $n-1$)')
ax.set_xscale('log'); ax.set_yscale('symlog', linthresh=3e-4); ax.set_ylim(0, 1); ax.set_xlabel('$n$'); ax.set_ylabel(r'$\mathbb{P}(|S^2-\sigma^2|>0.2)$'); ax.legend()
fs.save(fig, 'ch22_rp_samplevar', params=dict(reps=R, eps=e2, dist='N(0,1), sigma^2=1')); plt.close(fig)
# C: fixed-design regression
a, b, sig = 1.0, 2.0, 1.0
def design(kind, m):
    return np.arange(1, m + 1) / m if kind == 'eq' else 2.0 ** -np.arange(1, m + 1)
def wv(x):
    xb = x.mean(); Sxx = ((x - xb)**2).sum(); w = (x - xb) / Sxx; v = 1 / len(x) - xb * w; return w, v, Sxx
x = design('eq', 20); w, v, S = wv(x); print('C identities: sum w %.1e, sum x w %.12f, sum v %.12f, sum x v %.1e' % (w.sum(), (x*w).sum(), v.sum(), (x*v).sum()))
ms = [5, 10, 20, 40, 80, 160, 320]; fig, ax = plt.subplots()
for kind, st, lab in (('eq', 'ko-', r'$x_i=i/n$'), ('geo', 'rs--', r'$x_i=2^{-i}$')):
    sd_th = []; sd_mc = []
    for m in ms:
        x = design(kind, m); w, v, S = wv(x); sd_th.append(sig / np.sqrt(S))
        y = a + b * x + sig * rng.standard_normal((20000, m)); bh = y @ w
        sd_mc.append(bh.std()); ah = y @ v
        if m == 20: print('C', kind, 'm=20: mean ahat %.3f bhat %.3f, sd bhat mc %.4f th %.4f, sd ahat mc %.4f th %.4f' % (ah.mean(), bh.mean(), bh.std(), sig/np.sqrt(S), ah.std(), sig*np.sqrt((v**2).sum())))
    print('C', kind, 'sd_th', np.round(sd_th, 3), 'mc', np.round(sd_mc, 3))
    ax.plot(ms, sd_th, st, mfc='none', label=lab + ' (theory)'); ax.plot(ms, sd_mc, st[0] + '.', label=lab + ' (simulation)')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('number of data $n$'); ax.set_ylabel(r'standard deviation of $\hat b$'); ax.legend()
fs.save(fig, 'ch22_rp_regression', params=dict(a=a, b=b, sigma=sig, reps=20000)); plt.close(fig)
# D: mean ergodicity, AR(1) correlation rho^|k| versus random constant
rho = 0.9; Ns = np.array([1, 3, 10, 30, 100, 300, 1000])
def varmean(N):
    k = np.arange(-N + 1, N); return ((1 - abs(k) / N) * rho**abs(k)).sum() / N
vm = np.array([varmean(N) for N in Ns]); print('D var of mean', dict(zip(Ns, np.round(vm, 4))), 'asymptote (1+rho)/(1-rho)/N=', 19 / 1000)
mc = []
for N in Ns[:6]:
    z = rng.standard_normal((4000, N)); X = np.zeros_like(z); X[:, 0] = z[:, 0]
    for t in range(1, N): X[:, t] = rho * X[:, t-1] + np.sqrt(1 - rho**2) * z[:, t]
    mc.append(X.mean(axis=1).var())
print('D mc', np.round(mc, 4))
fig, ax = plt.subplots()
ax.plot(Ns, vm, 'ko-', label=r'AR(1), $C(k)=0.9^{|k|}$ (theory)'); ax.plot(Ns[:6], mc, 'bx', label='AR(1) simulation'); ax.plot(Ns, np.ones_like(Ns, float), 'r--', label=r'random constant $X_t=A$, $C(k)=1$')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('record length $N$'); ax.set_ylabel(r'$\mathrm{Var}(\bar X_N)$'); ax.legend(loc='lower left')
fs.save(fig, 'ch20_rp_ergodic', params=dict(rho=rho, reps=4000)); plt.close(fig)
# E: Cauchy-Schwarz
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.3))
al = np.linspace(-0.5, 2.5, 200); axs[0].plot(al, 2 * al**2 + 3 - 4 * al, 'k-'); axs[0].plot([1], [1], 'ro'); axs[0].axhline(0, color='b', ls=':')
axs[0].set_xlabel(r'$\alpha$'); axs[0].set_ylabel(r'$\mathbb{E}(\alpha X-Y)^2$'); axs[0].annotate(r'min $=1$ at $\alpha^*=1$', (1, 1), (-0.45, 3.2), arrowprops=dict(arrowstyle='->'))
X = rng.standard_normal(300)
cases = [(r'$\rho=0.9$', 0.9 * X + np.sqrt(1 - .81) * rng.standard_normal(300), 'k', 'o'), (r'$\rho=-1$', -1.5 * X + 0.5, 'r', 's'), (r'$Y=X^2,\ \rho\approx0$', X**2, 'b', '^')]
for lab, Y, c, mk in cases:
    print('E', lab, 'sample corr', round(np.corrcoef(X, Y)[0, 1], 3)); axs[1].plot(X, Y, mk, color=c, ms=3, mfc='none', ls='', label=lab)
axs[1].set_xlabel('$X$'); axs[1].set_ylabel('$Y$'); axs[1].legend(fontsize=8, loc='upper center', ncol=1); axs[1].set_ylim(-4, 8)
fs.save(fig, 'ch20_rp_cs', params=dict(n=300)); plt.close(fig)
print('mean ergodic numbers: moving avg check'); 
