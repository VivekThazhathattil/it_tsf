import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree
rng = np.random.default_rng(23)
# ---- Q1: information and correlation dimension of Henon
a, b = 1.4, .3; M = 400000; xy = np.empty((M, 2)); x, y = .1, .1
for i in range(1000): x, y = 1-a*x*x+y, b*x
for i in range(M): x, y = 1-a*x*x+y, b*x; xy[i] = x, y
j = np.arange(1, 9); H = []
mn = xy.min(0); mx = xy.max(0)
for jj in j:
    eps = 2.0**-jj*3.0  # box size
    ij = np.floor((xy-mn)/eps).astype(np.int64); key = ij[:, 0]*100000+ij[:, 1]
    _, cnt = np.unique(key, return_counts=True); p = cnt/cnt.sum(); H.append(-(p*np.log2(p)).sum())
H = np.array(H); lx = j+np.log2(1/3.0)  # log2(1/eps)
print('H', H.round(3)); print('local slopes', np.diff(H)); 
sub = xy[rng.choice(M, 20000, replace=False)]; tr = cKDTree(sub)
rs = np.logspace(-3.2, -0.3, 15); C = np.array([(tr.count_neighbors(tr, r)-len(sub))/(len(sub)*(len(sub)-1)) for r in rs])
sl = np.diff(np.log(C))/np.diff(np.log(rs)); print('corr local slopes', sl.round(3))
D2 = np.polyfit(np.log(rs[4:11]), np.log(C[4:11]), 1)[0]; D1 = np.polyfit(lx[2:6], H[2:6], 1)[0]; print('D1', D1, 'D2', D2)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(lx, H, 'ko-'); ax[0].plot(lx[2:6], np.polyval(np.polyfit(lx[2:6], H[2:6], 1), lx[2:6]), 'r--', lw=2, label='slope $%.2f$' % D1)
ax[0].set_xlabel(r'$\log_2(1/\varepsilon)$ ($\varepsilon$ in units of the map)'); ax[0].set_ylabel(r'Shannon entropy $H(\varepsilon)$ (bit)'); ax[0].legend(loc='lower right')
ax[1].loglog(rs, C, 'ko-'); ax[1].loglog(rs[4:11], np.exp(np.polyval(np.polyfit(np.log(rs[4:11]), np.log(C[4:11]), 1), np.log(rs[4:11]))), 'r--', lw=2, label='slope $%.2f$' % D2)
ax[1].set_xlabel('radius $r$'); ax[1].set_ylabel('correlation integral $C(r)$'); ax[1].legend(loc='lower right')
fig.tight_layout(); fs.save(fig, 'ch23_more4_dim', params=dict(a=a, b=b, M=M))
# ---- Lorenz data
def lorenz(t, s, sg=10., r=28., bb=8/3): return [sg*(s[1]-s[0]), s[0]*(r-s[2])-s[1], s[0]*s[1]-bb*s[2]]
dt = .02; T = 400
sol = solve_ivp(lorenz, [0, T+20], [1, 1, 1], t_eval=np.arange(20, T+20, dt), rtol=1e-9, atol=1e-11); X = sol.y[0]; print('Lorenz N', len(X), 'std x', X.std())
def embed(s, m, tau): n = len(s)-(m-1)*tau; return np.stack([s[i*tau:i*tau+n] for i in range(m)], 1)
J = np.eye(2); ls_ = np.zeros(2); x, y = .1, .1; nl_ = 200000
for i in range(1000): x, y = 1-a*x*x+y, b*x
for i in range(nl_):
    Jm = np.array([[-2*a*x, 1], [b, 0]]); J = Jm@J if False else Jm@Q_ if 'Q_' in globals() else Jm
    Q_, R_ = np.linalg.qr(J); ls_ += np.log(np.abs(np.diag(R_))); x, y = 1-a*x*x+y, b*x
ls_ /= nl_; print('Henon Lyapunov', ls_, 'KY', 1+ls_[0]/abs(ls_[1]))
# ---- Q2 Rosenstein
def rosen(s, m=5, tau=8, theiler=100, nsteps=120, nsub=3000):
    E = embed(s, m, tau); n = len(E)-nsteps; tree = cKDTree(E[:n]); idx = rng.choice(n, nsub, replace=False)
    d, nb = tree.query(E[idx], k=60); out = np.full(nsub, -1)
    for r in range(nsub):
        for c in range(1, 60):
            if abs(nb[r, c]-idx[r]) > theiler: out[r] = nb[r, c]; break
    ok = out >= 0; idx = idx[ok]; out = out[ok]; res = []
    for k in range(nsteps):
        dd = np.linalg.norm(E[idx+k]-E[out+k], axis=1); dd = dd[dd > 0]; res.append(np.log(dd).mean())
    return np.arange(nsteps)*dt, np.array(res)
fig, ax = plt.subplots(figsize=(5.2, 3.3)); lam = {}
for nl, c, ls in ((0, 'k', '-'), (0.02, 'r', '--'), (0.2, 'b', '-.')):
    s = X+nl*X.std()*rng.standard_normal(len(X)); t, r = rosen(s); sel = (t > 0.8) & (t < 1.8)
    lam[nl] = np.polyfit(t[sel], r[sel], 1)[0]; ax.plot(t, r-r[0], c+ls, label='noise %g%% of std (slope %.2f)' % (nl*100, lam[nl]))
    if nl == 0: r0 = np.interp(.8, t, r-r[0])
tt = np.linspace(.4, 2.2, 10); ax.plot(tt, r0+0.906*(tt-.8), 'g:', lw=2, label=r'reference slope $0.906$'); ax.axvspan(.8, 1.8, color='0.9', zorder=0)
print('rosen', lam)
ax.set_xlabel('time $t$'); ax.set_ylabel(r'$\langle\ln d(t)\rangle-\langle\ln d(0)\rangle$'); ax.set_ylim(-.2, 3.2); ax.legend(fontsize=8, loc='lower right'); fig.tight_layout(); fs.save(fig, 'ch23_more4_rosenstein', params=dict(m=5, tau=8, dt=dt))
# ---- Q3 oversampling
lt = np.logspace(-3, 1, 200); rho = np.exp(-lt)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for r_, c, ls in ((0, 'k', '-'), (.01, 'r', '--'), (.1, 'b', '-.')):
    ro = rho/(1+r_); I = -.5*np.log2(1-ro**2); ax[0].semilogx(lt, I, c+ls, label='noise/signal variance $=%g$' % r_)
ax[0].set_xlabel(r'$\lambda\Delta t$'); ax[0].set_ylabel(r'$I(x_t;x_{t+\Delta t})$ (bit)'); ax[0].set_ylim(0, 8); ax[0].legend(fontsize=8, loc='upper right')
ax[1].semilogx(lt, .5*np.log2(2*np.pi*np.e*(1-rho**2)), 'k-'); ax[1].set_xlabel(r'$\lambda\Delta t$'); ax[1].set_ylabel('cond. entropy (bit)')
fig.tight_layout(); fs.save(fig, 'ch23_more4_oversample')
for l_ in (1., .1, .01, .001):
    r_ = np.exp(-l_); print('lam dt', l_, 'I', -.5*np.log2(1-r_**2), 'noisy r=.1', -.5*np.log2(1-(r_/1.1)**2), 'noisy r=.01', -.5*np.log2(1-(r_/1.01)**2))
print('limit r=.1', -.5*np.log2(1-(1/1.1)**2), 'r=.01', -.5*np.log2(1-(1/1.01)**2))
# ---- Q4 FNN
def fnn(s, mmax=8, tau=10, rtol=15., atol_=2.):
    out = []; sd = s.std()
    for m in range(1, mmax+1):
        E = embed(s, m+1, tau); Em = E[:, :m]; tree = cKDTree(Em); d, nb = tree.query(Em, k=2); d = d[:, 1]; nb = nb[:, 1]
        ok = d > 0; extra = np.abs(E[:, m]-E[nb, m]); out.append(np.mean((extra[ok]/d[ok] > rtol) | (extra[ok]/sd > atol_)))
    return np.array(out)
Xs = X[::1][:8000]
f_clean = fnn(Xs); f_noisy = fnn(Xs+0.05*Xs.std()*rng.standard_normal(len(Xs)))
ar = np.zeros(8000); w = rng.standard_normal(8000)
for i in range(1, 8000): ar[i] = .98*ar[i-1]+w[i]
f_ar = fnn(ar); f_wn = fnn(rng.standard_normal(8000))
print('FNN clean', f_clean.round(3)); print('noisy', f_noisy.round(3)); print('AR', f_ar.round(3)); print('white', f_wn.round(3))
ms = np.arange(1, 9); fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(ms, f_clean, 'ko-', label='Lorenz $x(t)$'); ax.plot(ms, f_noisy, 'rs--', label='Lorenz $x(t)$ + 5% noise'); ax.plot(ms, f_ar, 'b^-.', label='AR(1) noise, $\\phi=0.98$'); ax.plot(ms, f_wn, 'cv:', label='white noise')
ax.set_xlabel('embedding dimension $m$'); ax.set_ylabel('fraction of false neighbours'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch23_more4_fnn', params=dict(tau=10, rtol=15))
