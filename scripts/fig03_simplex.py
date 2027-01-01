from figstyle import *
from scipy.optimize import brentq
s3 = np.sqrt(3)/2
xy = lambda p: np.array([p[1]+0.5*p[2], s3*p[2]])
def tri(ax):
    V = np.array([[0, 0], [1, 0], [0.5, s3], [0, 0]]); ax.plot(V[:, 0], V[:, 1], 'k-', lw=0.8)
    for lab, v, off, ha in [(r'$a=1$', V[0], (-0.02, -0.05), 'right'), (r'$a=2$', V[1], (0.02, -0.05), 'left'), (r'$a=3$', V[2], (0, 0.03), 'center')]: ax.text(v[0]+off[0], v[1]+off[1], lab, fontsize=8, ha=ha)
    ax.set_aspect('equal'); ax.axis('off')
G = np.mgrid[0:1:500j, 0:1:500j]; X, Y = G[1]*1.0, G[0]*s3  # grid in plane
def bary(X, Y):
    p3 = Y/s3; p2 = X-0.5*p3; p1 = 1-p2-p3; return p1, p2, p3
def Dmap(Q, X, Y):
    p = np.array(bary(X, Y)); ok = (p >= 0).all(0); out = np.full(X.shape, np.nan)
    pp = np.where(p > 1e-12, p, 1e-12); out[ok] = np.sum(np.where(p > 1e-12, p*np.log2(pp/np.array(Q)[:, None, None]), 0), 0)[ok]; return out
D = lambda p, q: np.sum(p*np.log2(p/q))
# ---- Chernoff geometry
P0 = np.array([0.60, 0.30, 0.10]); P1 = np.array([0.12, 0.33, 0.55]); g = np.log2(P1/P0)
Pl = lambda l: P0**(1-l)*P1**l/np.sum(P0**(1-l)*P1**l)
ls = brentq(lambda l: Pl(l)@g, 0, 1); Ps = Pl(ls); C = D(Ps, P0)
fig, ax = plt.subplots(figsize=(4.8, 4.4)); tri(ax)
p = np.array(bary(X, Y)); ok = (p >= 0).all(0); E = np.where(ok, np.tensordot(g, p, 1), np.nan)
ax.contourf(X, Y, E, levels=[0, 1e3], colors=['#f3d9d9']); ax.contour(X, Y, E, levels=[0], colors='k', linewidths=1.2)
lv = sorted([0.05, 0.1, 0.2, 0.4, 0.7, 1.0, C]); ic = [l == C for l in lv]
ax.contour(X, Y, Dmap(P0, X, Y), levels=lv, colors=['r' if c else '0.6' for c in ic], linewidths=[1.4 if c else 0.6 for c in ic], linestyles=['--' if c else '-' for c in ic])
L = np.linspace(0, 1, 200); cur = np.array([xy(Pl(l)) for l in L]); ax.plot(cur[:, 0], cur[:, 1], 'b-', lw=1.4)
for P, lab, off in [(P0, r'$P_0$', (-0.04, 0.0)), (P1, r'$P_1$', (0.03, 0.0)), (Ps, r'$P_{\lambda^*}$', (0.075, -0.012))]:
    q = xy(P); ax.plot(*q, 'ko', ms=4); ax.text(q[0]+off[0], q[1]+off[1], lab, fontsize=9, ha='center')
ax.text(0.80, 0.50, r'$\mathcal{E}$: $\mathbb{E}_P[g]\geq 0$', fontsize=8, color='k', ha='center'); ax.text(0.50, 0.085, r'$\mathbb{E}_P[g]=0$', fontsize=8, rotation=0, ha='center') if False else None
ax.text(0.30, 0.66, r'level sets of $D(P\|P_0)$' + '\n' + r'dashed: $D=C=%.3f$ bits' % C, fontsize=7, ha='right', color='0.3')
fig.tight_layout(); save(fig, 'ch03_simplex_chernoff', params=dict(P0=P0.tolist(), P1=P1.tolist(), lam_star=ls, C=C))
print('Chernoff', ls, C, D(Ps, P1))
# ---- information radius via Blahut-Arimoto
W = np.array([[0.70, 0.20, 0.10], [0.10, 0.70, 0.20], [0.25, 0.10, 0.65], [0.34, 0.33, 0.33]])
pi = np.ones(4)/4
for _ in range(20000):
    Q = pi@W; d = np.array([D(w, Q) for w in W]); pi = pi*2**d; pi /= pi.sum()
Q = pi@W; d = np.array([D(w, Q) for w in W]); R = (pi*d).sum()
fig, ax = plt.subplots(figsize=(4.8, 4.4)); tri(ax)
lv = sorted([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, R]); ic = [l == R for l in lv]
ax.contour(X, Y, Dmap(Q, X, Y), levels=lv, colors=['r' if c else '0.7' for c in ic], linewidths=[1.4 if c else 0.6 for c in ic], linestyles=['--' if c else '-' for c in ic])
for i, w in enumerate(W):
    q = xy(w); ax.plot(*q, 'ko', ms=4, mfc='k' if pi[i] > 1e-6 else 'w'); ax.text(q[0]-0.03, q[1]+0.02, r'$P^{(%d)}$' % (i+1), fontsize=8, ha='right')
q = xy(Q); ax.plot(*q, 'bs', ms=5); ax.text(q[0]+0.02, q[1]-0.05, r'$Q^*$', color='b', fontsize=9)
fig.tight_layout(); save(fig, 'ch03_inforadius', params=dict(W=W.tolist(), Qstar=Q.tolist(), pi=pi.tolist(), R=R))
print('radius', R, pi, d)
