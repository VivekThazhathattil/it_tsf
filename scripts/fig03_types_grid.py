from figstyle import *
P0, P1 = np.array([.6, .3, .1]), np.array([.12, .33, .55]); g = np.log2(P1/P0)
kl = lambda p, q: np.sum(np.where(p > 0, p*np.log2(np.where(p > 0, p, 1)/q), 0))
from scipy.optimize import brentq
def tilt(l): w = P0**(1-l)*P1**l; return w/w.sum()
ls = brentq(lambda l: tilt(l)@g, 0, 1); Ps = tilt(ls); C = kl(Ps, P0)
xy = lambda P: (P[..., 1]+P[..., 2]/2, P[..., 2]*np.sqrt(3)/2)
fig, ax = plt.subplots(1, 2, figsize=(6.8, 3.2), gridspec_kw=dict(width_ratios=[1.1, 1]))
n = 12; ins = []; out = []
for i in range(n+1):
    for j in range(n+1-i):
        t = np.array([i, j, n-i-j])/n; (ins if t@g >= 0 else out).append(t)
ins, out = np.array(ins), np.array(out)
T3=np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 0, 0.]]); ax[0].plot(T3[:, 1]+T3[:, 2]/2, T3[:, 2]*np.sqrt(3)/2, 'k-', lw=.8)
ax[0].plot(*xy(out), 'o', mfc='none', mec='0.5', ms=3); ax[0].plot(*xy(ins), 'o', color='b', ms=3)
a = np.linspace(0, 1, 200); L = np.array([tilt(l) for l in a]); ax[0].plot(*xy(L), 'g-', lw=1)
# boundary line E_P[g]=0: parametrize by intersection with edges
pts = []
for e in ([0, 1], [0, 2], [1, 2]):
    u, v = np.eye(3)[e[0]], np.eye(3)[e[1]]
    if (u@g)*(v@g) < 0: s = (u@g)/((u@g)-(v@g)); pts.append(u+s*(v-u))
pts = np.array(pts); ax[0].plot(*xy(pts), 'r--', lw=1.2)
ax[0].plot(*xy(Ps), 'rs', ms=6); ax[0].plot(*xy(P0), 'k^', ms=6); ax[0].plot(*xy(P1), 'k^', ms=6)
ax[0].text(*(np.array(xy(P0))+[-.03, -.07]), r'$P_0$', fontsize=9); ax[0].text(*(np.array(xy(P1))+[.0, .03]), r'$P_1$', fontsize=9)
ax[0].text(*(np.array(xy(Ps))+[.02, -.07]), r'$P^*$', fontsize=9, color='r'); ax[0].set_aspect('equal'); ax[0].axis('off')
nn = np.arange(5, 301); best = []
for m in nn:
    bb = 9
    for i in range(m+1):
        j = np.arange(m+1-i); t = np.stack([np.full_like(j, i), j, m-i-j], 1)/m
        ok = t@g >= 0; 
        if ok.any():
            tt = t[ok]; d = np.sum(np.where(tt > 0, tt*np.log2(np.where(tt > 0, tt, 1)/P0), 0), 1); bb = min(bb, d.min())
    best.append(bb)
ax[1].plot(nn, best, 'k-', lw=.9); ax[1].axhline(C, color='r', ls='--'); ax[1].set_ylim(.28, .4)
ax[1].set_xlabel(r'number of samples $n$'); ax[1].set_ylabel(r'$\min_{\tau\in\mathcal{T}_n\cap\mathcal{E}}D(\tau\|P_0)$ (bits)')
print(C, ls, Ps, best[:3], best[-1])
fig.tight_layout(); save(fig, 'ch03_types_grid', params=dict(n_grid=12, C=C))
