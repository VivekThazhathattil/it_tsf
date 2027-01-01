"""Lorenz-63: attractor, Lyapunov exponents (Benettin), error growth, predictability time, FSLE."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
plt = fs.plt
sg, rho, bt = 10.0, 28.0, 8/3
def f(s):
    x, y, z = s[..., 0], s[..., 1], s[..., 2]
    return np.stack([sg*(y-x), x*(rho-z)-y, x*y-bt*z], -1)
def rk4(s, dt):
    k1 = f(s); k2 = f(s+dt/2*k1); k3 = f(s+dt/2*k2); k4 = f(s+dt*k3); return s+dt/6*(k1+2*k2+2*k3+k4)
dt = 0.005
# ---- Lyapunov spectrum via QR (Benettin) with tangent propagation
def jac(s):
    x, y, z = s; return np.array([[-sg, sg, 0], [rho-z, -1, -x], [y, x, -bt]])
s = np.array([1., 1, 1])
for i in range(4000): s = rk4(s, dt)
def aug(y):
    s_, Qm = y[:3], y[3:].reshape(3, 3); return np.r_[f(s_), (jac(s_)@Qm).ravel()]
def rk4a(y, h):
    k1 = aug(y); k2 = aug(y+h/2*k1); k3 = aug(y+h/2*k2); k4 = aug(y+h*k3); return y+h/6*(k1+2*k2+2*k3+k4)
y = np.r_[s, np.eye(3).ravel()]; acc = np.zeros(3); T = 0
for i in range(300000):
    y = rk4a(y, dt)
    if i % 20 == 19:
        Q, R = np.linalg.qr(y[3:].reshape(3, 3)); acc += np.log(np.abs(np.diag(R))); T += 20*dt; y[3:] = Q.ravel()
lams = acc/T; print('Lyapunov spectrum', lams, 'sum', lams.sum(), 'expected sum', -(sg+1+bt))
l1 = lams[0]
# ---- ensemble of nearby pairs: error growth
rng = np.random.default_rng(3); M = 300
base = np.empty((M, 3)); s = np.array([1., 1, 1])
for i in range(4000): s = rk4(s, dt)
for m in range(M):
    for i in range(200): s = rk4(s, dt)
    base[m] = s
def evolve_pairs(d0, tmax, dtsave=0.05):
    a = base.copy(); u = rng.normal(size=(M, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; b = a+d0*u
    ts = []; ds = []
    nst = int(tmax/dt); k = int(dtsave/dt)
    for i in range(nst):
        a = rk4(a, dt); b = rk4(b, dt)
        if i % k == 0: ts.append((i+1)*dt); ds.append(np.linalg.norm(a-b, axis=1))
    return np.array(ts), np.array(ds)
t, d = evolve_pairs(1e-8, 40)
fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.7))
L = np.empty((60000, 3)); s = np.array([1., 1, 1])
for i in range(2000): s = rk4(s, dt)
for i in range(60000): s = rk4(s, 0.005); L[i] = s
ax[0].plot(L[:, 0], L[:, 2], 'k-', lw=0.25); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$z$')
ax[1].semilogy(t, d[:, :5], color='0.7', lw=0.6); ax[1].semilogy(t, np.exp(np.log(d).mean(1)), 'k-', label='geometric mean')
tt = np.linspace(0, 22, 10); ax[1].semilogy(tt, 1e-8*np.exp(l1*tt), 'r--', label=r'$\delta_0e^{\lambda_1t}$')
ax[1].set_xlabel('time $t$'); ax[1].set_ylabel(r'separation $\delta(t)$'); ax[1].legend(fontsize=7, loc='lower right'); ax[1].set_ylim(1e-9, 1e2)
# predictability time to reach tolerance Delta=2 vs initial error
Delta = 2.0; d0s = 10.0**np.arange(-12, -1, 2.0); tp = []
for d0 in d0s:
    a = base.copy(); u = rng.normal(size=(M, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; b = a+d0*u
    t_hit = np.full(M, np.nan); i = 0
    while np.isnan(t_hit).any() and i < 20000:
        a = rk4(a, dt); b = rk4(b, dt); i += 1
        hit = np.isnan(t_hit) & (np.linalg.norm(a-b, axis=1) > Delta); t_hit[hit] = i*dt
    tp.append(np.nanmean(t_hit)); print('d0', d0, 'tp', tp[-1], 'pred', np.log(Delta/d0)/l1)
tp = np.array(tp)
ax[2].plot(np.log(1/d0s), tp, 'ko', label='simulation (mean of 300)'); xx = np.linspace(0, 29, 5)
ax[2].plot(xx, (xx+np.log(Delta))/l1, 'r--', label=r'$\ln(\Delta/\delta_0)/\lambda_1$')
ax[2].set_xlabel(r'$\ln(1/\delta_0)$'); ax[2].set_ylabel('predictability time $t_p$'); ax[2].legend(fontsize=7)
fs.save(fig, 'ch23_lorenz', params=dict(sigma=sg, rho=rho, beta=bt, lam=list(lams), Delta=Delta, M=M))
# ---- FSLE
rt = np.sqrt(2); deltas = 1e-6*rt**np.arange(0, 38); a = base.copy(); u = rng.normal(size=(M, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; b = a+deltas[0]*u
Tm = np.zeros((M, len(deltas)-1)); cur = np.zeros(M, int); tc = np.zeros(M); i = 0
while (cur < len(deltas)-1).any() and i < 40000:
    a = rk4(a, dt); b = rk4(b, dt); i += 1; dd = np.linalg.norm(a-b, axis=1)
    for m in np.where(cur < len(deltas)-1)[0]:
        while cur[m] < len(deltas)-1 and dd[m] >= deltas[cur[m]+1]:
            Tm[m, cur[m]] = i*dt - tc[m]; tc[m] = i*dt; cur[m] += 1
ok = (Tm > 0).all(0) | True
Tmean = np.array([Tm[Tm[:, j] > 0, j].mean() if (Tm[:, j] > 0).any() else np.nan for j in range(Tm.shape[1])])
fs_ = np.log(rt)/Tmean
fig, ax = plt.subplots(figsize=(4.6, 3.1))
ax.loglog(deltas[:-1], fs_, 'ko-', ms=3, label='Lorenz-63 FSLE'); ax.axhline(l1, color='r', ls='--', label=r'$\lambda_1$')
dd_ = np.logspace(-0.5, 1.2, 5); ax.loglog(dd_, 0.9*(dd_/dd_[0])**(-2/3)*fs_[np.argmin(abs(deltas[:-1]-dd_[0]))]/0.9, 'b:', label=r'$\delta^{-2/3}$ (K41-like)')
ax.set_xlabel(r'error size $\delta$'); ax.set_ylabel(r'FSLE $\lambda(\delta)$'); ax.legend(fontsize=8)
fs.save(fig, 'ch23_fsle', params=dict(M=M, r=float(rt)))
print('fsle', np.round(fs_, 3))
