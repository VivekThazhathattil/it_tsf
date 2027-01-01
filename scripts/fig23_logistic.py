"""Logistic map: bifurcation diagram, Lyapunov exponent, and block entropies (Pesin check)."""
from fig23_common import *
def lyap_vec(rs, n=20000, burn=1000):
    x = np.full(len(rs), 0.3); s = np.zeros(len(rs))
    for i in range(burn): x = rs*x*(1-x)
    for i in range(n): x = rs*x*(1-x); s += np.log(np.abs(rs*(1-2*x)) + 1e-300)
    return s/n
rs = np.linspace(2.8, 4.0, 1200); lam = lyap_vec(rs, 50000)
fig, ax = plt.subplots(2, 1, figsize=(5.2, 4.8), sharex=True)
X = np.full(len(rs), 0.3)
for i in range(500): X = rs*X*(1-X)
for i in range(120):
    X = rs*X*(1-X); ax[0].plot(rs, X, 'k.', ms=0.3, rasterized=True)
ax[0].set_ylabel('attractor $x_n$')
ax[1].plot(rs, lam, 'k-', lw=0.6); ax[1].axhline(0, color='r', ls='--'); ax[1].set_xlabel('control parameter $r$'); ax[1].set_ylabel(r'$\lambda$ (nat/iteration)')
ax[1].set_ylim(-2, 0.8)
fs.save(fig, 'ch23_logistic', params=dict(rmin=2.8, rmax=4))
for r in [3.5, 3.7, 3.9, 4.0]: print('lambda', r, lyap_vec(np.array([r]), 2000000)[0])
M = 1  # symbol sequences: run many independent orbits in parallel (vectorised), 200 orbits x 15000 steps
def sym(r, nor=200, T=15000):
    x = np.random.default_rng(5).uniform(0.1, 0.9, nor); out = np.empty((nor, T), np.uint8)
    for i in range(500): x = r*x*(1-x)
    for i in range(T): x = r*x*(1-x); out[:, i] = x > 0.5
    return out
def Hn(S, n):
    nor, T = S.shape; w = np.zeros((nor, T-n+1), np.int64)
    for j in range(n): w = 2*w + S[:, j:T-n+1+j]
    p = np.bincount(w.ravel(), minlength=2**n)/w.size; p = p[p > 0]; return -(p*np.log2(p)).sum()
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0)); ns = np.arange(1, 15)
for r, c, ls in zip([3.5, 3.7, 3.9, 4.0], 'kbrg', fs.LS):
    S = sym(r); H = np.array([Hn(S, n) for n in ns])
    ax[0].plot(ns, H, color=c, ls=ls, marker='o', ms=3, label='$r=%.1f$' % r)
    print(r, 'h_n', np.round(np.diff(H)[-4:], 3), 'lambda/ln2', round(lyap_vec(np.array([r]), 2000000)[0]/np.log(2), 3))
ax[0].plot(ns, ns, 'k:', lw=0.8); ax[0].text(7.0, 9.5, 'maximal: $n$ bits', fontsize=8)
ax[0].set_xlabel('word length $n$'); ax[0].set_ylabel('block entropy $H_n$ (bits)'); ax[0].legend(fontsize=8)
rr = np.array([3.55, 3.6, 3.65, 3.7, 3.75, 3.8, 3.85, 3.9, 3.95, 4.0]); hh = []
ll = lyap_vec(rr, 500000)/np.log(2)
for r in rr:
    S = sym(r, 400, 12000); H = [Hn(S, n) for n in (10, 11, 12)]; hh.append(H[2]-H[1])
ax[1].plot(rr, ll, 'k-', label=r'$\lambda/\ln2$'); ax[1].plot(rr, hh, 'ro', ms=4, label=r'$H_{12}-H_{11}$ (symbolic)')
ax[1].set_xlabel('$r$'); ax[1].set_ylabel('bits per iteration'); ax[1].legend(fontsize=8)
print(list(zip(rr, np.round(hh, 3), np.round(ll, 3))))
fs.save(fig, 'ch23_logistic_ks', params=dict(orbits=400, T=12000))
