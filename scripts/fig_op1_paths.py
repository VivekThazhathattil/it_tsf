"""OP1: (a) full-batch vs mini-batch GD paths on a least-squares loss (kappa~99); (b) GD, heavy ball, Adam on a quadratic rotated by 45 deg."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(1)
N = 10000; X = rng.standard_normal((N, 2)) * np.array([1, 0.1]); y = X @ np.array([1., -1.]) + 0.5 * rng.standard_normal(N)
H = X.T @ X / N; ths = np.linalg.solve(H, X.T @ y / N)
loss = lambda t: 0.5 * np.mean((X @ t - y) ** 2)
eta, T, th0 = 1.5, 400, ths + np.array([0.6, 2.5])
def path(B):
    t = th0.copy(); P = [t.copy()]
    for _ in range(T):
        i = np.arange(N) if B == N else rng.integers(0, N, B)
        t = t - eta * X[i].T @ (X[i] @ t - y[i]) / len(i); P.append(t.copy())
    return np.array(P)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
g1, g2 = np.meshgrid(np.linspace(-0.2, 2.4, 200), np.linspace(-1.5, 3.8, 200))
Z = np.array([[loss(np.array([a, b])) - loss(ths) for a in g1[0]] for b in g2[:, 0]])
ax[0].contour(g1, g2, Z, levels=[0.003, 0.01, 0.03, 0.1, 0.3, 1], colors='0.7', linewidths=0.7)
for B, c, ls, lab in [(N, 'k', '-', r'$B=N$ (full batch)'), (100, 'b', '-.', r'$B=100$'), (30, 'r', '--', r'$B=30$')]:
    P = path(B); ax[0].plot(P[:, 0], P[:, 1], c=c, ls=ls, lw=1.0, label=lab)
ax[0].plot(*th0, 'ko', ms=4); ax[0].plot(*ths, 'k*', ms=8)
ax[0].set_xlabel(r'$\theta_1$'); ax[0].set_ylabel(r'$\theta_2$'); ax[0].legend(loc='lower right', fontsize=8)
ax[0].text(0.03, 0.04, '(a)', transform=ax[0].transAxes)
def rot(a): c, s = np.cos(a), np.sin(a); return np.array([[c, -s], [s, c]])
R = rot(np.pi / 4); Hq = R @ np.diag([1., 100.]) @ R.T; q0 = R @ np.array([10., 1.])
def opt(m, n, eta, a=0.9):
    th = q0.copy(); P = [th.copy()]; mm = np.zeros(2); v = np.zeros(2); vel = np.zeros(2)
    for t in range(1, n + 1):
        g = Hq @ th
        if m == 'gd': th = th - eta * g
        elif m == 'hb': vel = a * vel - eta * g; th = th + vel
        else:
            mm = .9 * mm + .1 * g; v = .999 * v + .001 * g * g
            th = th - eta * (mm / (1 - .9 ** t)) / (np.sqrt(v / (1 - .999 ** t)) + 1e-8)
        P.append(th.copy())
    return np.array(P)
gx, gy = np.meshgrid(np.linspace(-2, 9, 300), np.linspace(-6, 6, 300))
Q = 0.5 * (Hq[0, 0] * gx ** 2 + 2 * Hq[0, 1] * gx * gy + Hq[1, 1] * gy ** 2)
ax[1].contour(gx, gy, Q, levels=[1, 10, 30, 100, 300, 1000], colors='0.7', linewidths=0.7)
for m, c, ls, lab, n, e, a in [('gd', 'k', '-', 'gradient descent', 40, 0.019, 0), ('hb', 'r', '--', r'heavy ball', 25, 0.0331, 0.669), ('adam', 'b', '-.', 'Adam', 60, 0.3, 0)]:
    P = opt(m, n, e, a); ax[1].plot(P[:, 0], P[:, 1], c=c, ls=ls, lw=1.0, marker='.', ms=3, label=lab)
ax[1].plot(0, 0, 'k*', ms=8); ax[1].set_xlabel(r'$\theta_1$'); ax[1].set_ylabel(r'$\theta_2$'); ax[1].legend(loc='lower right', fontsize=8)
ax[1].text(0.03, 0.04, '(b)', transform=ax[1].transAxes)
fs.save(fig, 'ch34_op_paths', source_data=['simulated'], params=dict(eta_a=eta, T=T, N=N, seed=1))
