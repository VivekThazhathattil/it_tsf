"""Ch27: routes to chaos (logistic map: period doubling, Feigenbaum, intermittency), Stuart-Landau bifurcations, cylinder St(Re)."""
from figstyle import *
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
# ---- period doubling
f = lambda r, x: r*x*(1-x)
rs = np.linspace(2.8, 4.0, 1500); pts = []
for r in rs:
    x = 0.5
    for _ in range(500): x = f(r, x)
    for _ in range(120): x = f(r, x); pts.append((r, x))
pts = np.array(pts)
def g(r, n):
    x = 0.5
    for _ in range(2**n): x = f(r, x)
    return x-0.5
rn = [2.0]; guess = [3.2, 3.49, 3.55, 3.566, 3.5688, 3.56937]
sup = [2.0]
for n, gs in enumerate(guess, 1): sup.append(brentq(lambda r: g(r, n), gs-0.015 if n < 3 else gs-0.004, gs+0.012 if n < 3 else gs+0.0025)) if False else None
# robust: locate superstable roots by scanning
def roots(n, a, b, M=20000):
    r = np.linspace(a, b, M); v = np.array([g(q, n) for q in r]); idx = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]; return [brentq(lambda q: g(q, n), r[i], r[i+1]) for i in idx]
S = [2.0]
for n in range(1, 7):
    rr = [q for q in roots(n, S[-1]+2e-5, 3.5700, 4000 if n < 4 else 40000) if q > S[-1]+1e-5]; S.append(min(rr))
S = np.array(S); print('superstable r_n', S); print('delta_n', (S[1:-1]-S[:-2])/(S[2:]-S[1:-1]))
# ---- intermittency
rc = 1+np.sqrt(8); eps = np.array([4e-3, 2e-3, 1e-3, 5e-4, 2.5e-4, 1.2e-4, 6e-5]); rng = np.random.default_rng(3); L = []
for e in eps:
    r = rc-e; x = rng.uniform(0.2, 0.8); xs = np.empty(400000)
    for i in range(len(xs)): x = f(r, x); xs[i] = x
    lam = np.abs(xs[3:]-xs[:-3]) < 0.02   # laminar = nearly period 3
    # runs
    d = np.diff(np.r_[0, lam.astype(int), 0]); st = np.where(d == 1)[0]; en = np.where(d == -1)[0]; run = en-st; L.append(run[run > 6].mean()); print(e, L[-1])
L = np.array(L); sl_ = np.polyfit(np.log(eps), np.log(L), 1)[0]; print('slope', sl_)
r = rc-2.5e-4; x = 0.3; ser = []
for i in range(1500): x = f(r, x); ser.append(x)
fig, ax = plt.subplots(2, 2, figsize=(7.4, 5.0))
ax[0, 0].plot(pts[:, 0], pts[:, 1], 'k,', alpha=0.4, rasterized=True); ax[0, 0].plot(pts[:, 0], pts[:, 1], 'k.', ms=0.3, rasterized=True)
for q in S[1:7]: ax[0, 0].axvline(q, color='r', lw=0.4)
ax[0, 0].axvline(rc, color='b', ls='--', lw=0.7); ax[0, 0].text(3.84, 0.15, r'$r_c$', color='b'); ax[0, 0].set_xlabel('$r$'); ax[0, 0].set_ylabel(r'$x_n$ (attractor)')
ax[0, 0].text(2.85, 0.1, 'period doubling cascade'); ax[0, 0].text(3.45, 0.02, r'$r_\infty=3.5699$', fontsize=7)
ax[0, 1].plot(np.arange(1, 7), (S[1:7]-S[:6])[: 6], 'ko-', ms=3, label=r'$r_n-r_{n-1}$'); ax[0, 1].set_yscale('log'); ax[0, 1].set_xlabel('$n$'); ax[0, 1].set_ylabel(r'$r_n-r_{n-1}$ (superstable)')
dl = (S[1:-1]-S[:-2])/(S[2:]-S[1:-1]); ax[0, 1].text(0.35, 0.8, '$\\delta_n=$ '+', '.join(f'{d:.2f}' for d in dl[:5])+r'$\to4.669$', transform=ax[0, 1].transAxes, fontsize=7, ha='center')
ax[1, 0].plot(ser[:1500], 'k-', lw=0.6); ax[1, 0].set_xlabel('iteration $n$'); ax[1, 0].set_ylabel('$x_n$'); ax[1, 0].text(0.02, 0.05, r'$r=r_c-2.5\times10^{-4}$', transform=ax[1, 0].transAxes, fontsize=7)
ax[1, 1].loglog(eps, L, 'ko', ms=4); ax[1, 1].loglog(eps, L[0]*(eps/eps[0])**-0.5, 'r--', label=r'$\propto\epsilon^{-1/2}$'); ax[1, 1].set_xlabel(r'$\epsilon=r_c-r$'); ax[1, 1].set_ylabel(r'mean laminar length $\langle\ell\rangle$'); ax[1, 1].legend()
save(fig, 'ch27_chaos', params=dict(rc=rc, slope=float(sl_)))
# ---- Stuart-Landau
fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.7))
mu = np.linspace(-0.5, 0.5, 400); ax[0].plot(mu[mu > 0], np.sqrt(mu[mu > 0]), 'k-', label='supercritical'); ax[0].plot(mu[mu < 0], 0*mu[mu < 0], 'k-'); ax[0].plot(mu[mu > 0], 0*mu[mu > 0], 'k:')
m2 = np.linspace(-0.25, 0.5, 300); Ap = np.sqrt((1+np.sqrt(1+4*m2))/2); Am = np.sqrt(np.maximum((1-np.sqrt(1+4*m2))/2, 0))
ax[0].plot(m2, Ap, 'r-', label='subcritical (stable)'); ax[0].plot(m2[m2 < 0], Am[m2 < 0], 'r--', label='unstable'); ax[0].plot(mu[mu < 0], 0*mu[mu < 0], 'r-', lw=0.8)
ax[0].set_xlabel(r'$\mu\propto Re-Re_c$'); ax[0].set_ylabel(r'$|A|$'); ax[0].legend(fontsize=6.5, loc='upper left'); ax[0].set_ylim(-0.05, 1.3)
for m, ls, c in [(0.01, '-', 'k'), (0.04, '--', 'r'), (0.16, '-.', 'b')]:
    s = solve_ivp(lambda t, a: m*a-a**3, (0, 1200), [1e-3], t_eval=np.linspace(0, 1200, 600), rtol=1e-9); ax[1].plot(s.t, s.y[0]/np.sqrt(m), ls, color=c, label=f'$\\mu={m}$')
ax[1].set_xlabel('$t$'); ax[1].set_ylabel(r'$|A|/\sqrt{\mu}$'); ax[1].legend(fontsize=7)
Re = np.linspace(47, 190, 200); ax[2].plot(Re, -3.3265/Re+0.1816+1.6e-4*Re, 'k-'); ax[2].axvline(47, color='r', ls='--', lw=0.8); ax[2].text(52, 0.125, r'$Re_c\approx47$', color='r', fontsize=8)
ax[2].set_xlabel(r'$Re=UD/\nu$'); ax[2].set_ylabel(r'$St=fD/U$'); ax[2].set_ylim(0.1, 0.2)
save(fig, 'ch27_landau', params=dict(note='St(Re): Williamson 1989 correlation'))
