"""jrx item 3: edge density against threshold for correlation, mutual-information and transfer-entropy networks of a coupled linear system."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(7); N, T = 50, 4000
W = (rng.random((N, N)) < 0.05) * rng.uniform(0.5, 1.0, (N, N)); np.fill_diagonal(W, 0)   # W[i,j]: j drives i
A = 0.5*np.eye(N) + 0.3*W
rho = max(abs(np.linalg.eigvals(A)))
if rho > 0.95: A = 0.5*np.eye(N) + (0.45/(rho-0.5))*(A-0.5*np.eye(N))   # rescale so the spectral radius is 0.95
x = np.zeros((T, N)); e = rng.standard_normal((T, N))
for t in range(T-1): x[t+1] = A@x[t] + e[t]
x = x[200:]; n = len(x)-1
R = np.corrcoef(x.T); iu = np.triu_indices(N, 1); r = np.abs(R[iu]); mi = -0.5*np.log(1-r**2)
y0, y1 = x[:-1], x[1:]
def res_var(yn, regs):
    X = np.column_stack(regs + [np.ones(len(yn))]); b = np.linalg.lstsq(X, yn, rcond=None)[0]; return np.var(yn-X@b)
v1 = np.array([res_var(y1[:, i], [y0[:, i]]) for i in range(N)])
te = np.zeros((N, N))
for i in range(N):
    for j in range(N):
        if i != j: te[j, i] = 0.5*np.log(v1[i]/res_var(y1[:, i], [y0[:, i], y0[:, j]]))   # TE j -> i
off = ~np.eye(N, dtype=bool); tev = te[off]
true_u = ((W > 0) | (W.T > 0))[iu]
Wt = (W > 0).T   # Wt[j,i]=True if j->i
true_d = Wt[off]
th = np.logspace(-2, 0, 200)
def dens(v, tr): vn = v/v.max(); return np.array([(vn > t).mean() for t in th])
dr, dm, dt = dens(r, true_u), dens(mi, true_u), dens(tev, true_d)
print('N', N, 'true directed links', true_d.sum(), 'true undirected pairs', true_u.sum(), 'rho(A)', max(abs(np.linalg.eigvals(A))))
print('max r %.3f max MI %.3f nat max TE %.4f nat' % (r.max(), mi.max(), tev.max()))
for t in (0.1, 0.2, 0.3, 0.5):
    print('theta/max', t, 'density r %.3f MI %.3f TE %.3f' % tuple(np.interp(t, th, d) for d in (dr, dm, dt)))
def prec(v, tr, k):  # fraction of top-k that are true links
    idx = np.argsort(v)[::-1][:k]; return tr[idx].mean()
print('top-k precision, k=true count: r %.2f MI %.2f TE %.2f' % (prec(r, true_u, true_u.sum()), prec(mi, true_u, true_u.sum()), prec(tev, true_d, true_d.sum())))
print('median normalised value r %.3f MI %.3f TE %.3f' % (np.median(r/r.max()), np.median(mi/mi.max()), np.median(tev/tev.max())))
print('fraction of pairs with |r|>0.1: %.3f ; |r|>0.05: %.3f' % ((r > .1).mean(), (r > .05).mean()))
# threshold needed to keep 5% density, as fraction of max
for nm, v in (('r', r), ('MI', mi), ('TE', tev)): print(nm, '5%% density at theta/max = %.3f' % (np.quantile(v, 0.95)/v.max()))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
for d, l, s in ((dr, 'correlation $|r|$', '-'), (dm, 'mutual information', '--'), (dt, 'transfer entropy', '-.')): ax[0].loglog(th, np.maximum(d, 1e-4), s, label=l)
ax[0].set_xlabel('threshold / maximum value'); ax[0].set_ylabel('edge density'); ax[0].set_ylim(1e-3, 1.2); ax[0].legend(loc='lower left')
ax[1].scatter(r, mi, s=4, c='k'); g = np.linspace(0, r.max(), 100); ax[1].plot(g, -0.5*np.log(1-g**2), 'r-', lw=1.2, label='$-\\frac{1}{2}\\ln(1-r^2)$'); ax[1].plot(g, g**2/2, 'b--', lw=1.2, label='$r^2/2$')
ax[1].set_xlabel('$|r|$'); ax[1].set_ylabel('mutual information (nat)'); ax[1].legend(loc='upper left')
fig.subplots_adjust(wspace=0.38)
fs.save(fig, 'ch36_jrx_density', params=dict(N=N, T=T, seed=7))
