"""ch34 section 6b-i: learned closure for two-scale Lorenz-96 (truth run cached)."""
import numpy as np, os, time, figstyle as fs
import matplotlib.pyplot as plt
LS = fs.LS; rng = np.random.default_rng(8)
# ---- two-scale Lorenz 96 (K=8, J=32, F=20, h=1, c=10, b=10)
K, J, F, h, c, b = 8, 32, 20.0, 1.0, 10.0, 10.0
def tend(X, Y):  # Y shape (K,J), index j fastest within sector k
    Yf = Y.reshape(-1); coupling = (h*c/b)*Y.sum(1)
    dX = -np.roll(X, 1)*(np.roll(X, 2)-np.roll(X, -1))-X+F-coupling
    dY = -c*b*np.roll(Yf, -1)*(np.roll(Yf, -2)-np.roll(Yf, 1))-c*Yf+(h*c/b)*np.repeat(X, J)
    return dX, dY.reshape(K, J), coupling
def rk4(X, Y, dt):
    a1, b1, _ = tend(X, Y); a2, b2, _ = tend(X+0.5*dt*a1, Y+0.5*dt*b1); a3, b3, _ = tend(X+0.5*dt*a2, Y+0.5*dt*b2); a4, b4, _ = tend(X+dt*a3, Y+dt*b3)
    return X+dt/6*(a1+2*a2+2*a3+a4), Y+dt/6*(b1+2*b2+2*b3+b4)
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cache', 'l96_truth.npz')
if os.path.exists(CACHE): d = np.load(CACHE); Xs, Us = d['Xs'], d['Us']
else:
    X = F*0.5*np.ones(K)+rng.normal(size=K); Y = 0.1*rng.normal(size=(K, J)); dt = 0.001; t0 = time.time()
    for _ in range(10000): X, Y = rk4(X, Y, dt)
    Xs, Us = [], []; nrec = 60000
    for n in range(nrec*5):
        X, Y = rk4(X, Y, dt)
        if n % 5 == 4: Xs.append(X.copy()); Us.append((h*c/b)*Y.sum(1))
    Xs, Us = np.array(Xs), np.array(Us); os.makedirs(os.path.dirname(CACHE), exist_ok=True); np.savez(CACHE, Xs=Xs, Us=Us); print('truth run', round(time.time()-t0), 's')
print('L96 X mean, std', Xs.mean(), Xs.std(), 'U mean,std', Us.mean(), Us.std(), 'finite', np.isfinite(Xs).all())
import itertools
ntr = len(Xs)//2; Xtr_, Utr_, Xte_, Ute_ = Xs[:ntr], Us[:ntr], Xs[ntr:], Us[ntr:]
def feats1(X, deg): x = X/10; return np.stack([x**p for p in range(deg+1)], -1)
def feats3(X, deg):
    x = np.stack([np.roll(X, 1, -1), X, np.roll(X, -1, -1)], -1)/10; ex = [e for e in itertools.product(range(deg+1), repeat=3) if sum(e) <= deg]
    return np.stack([np.prod(x**np.array(e), -1) for e in ex], -1)
def fitclo(featfn, nsamp=None):
    Xa, Ua = (Xtr_, Utr_) if nsamp is None else (Xtr_[:nsamp], Utr_[:nsamp]); Fm = featfn(Xa).reshape(-1, featfn(Xa).shape[-1]); w = np.linalg.lstsq(Fm, Ua.reshape(-1), rcond=None)[0]
    return lambda X: featfn(X)@w
clos = {'none': (lambda X: 0.0*X, 'no closure'), 'deg1': (fitclo(lambda X: feats1(X, 1)), 'linear in $X_k$'), 'deg3': (fitclo(lambda X: feats1(X, 3)), 'cubic in $X_k$'),
        'deg9s': (fitclo(lambda X: feats1(X, 9), 400), 'degree 9, 2 time units of data'), 'nb5': (fitclo(lambda X: feats3(X, 5)), 'degree 5 in $X_{k-1},X_k,X_{k+1}$'), 'nb5s': (fitclo(lambda X: feats3(X, 5), 400), 'same, 2 time units of data')}
r2 = lambda fn: 1-np.mean((fn(Xte_)-Ute_)**2)/np.var(Ute_)
for nm, (fn, lab) in clos.items(): print('a-priori R2 test', nm, r2(fn) if nm != 'none' else 0.0, 'train R2', 1-np.mean((fn(Xtr_)-Utr_)**2)/np.var(Utr_) if nm != 'none' else 0.0)
def run_closed(fn, T=2000.0, dt=0.005):
    X = Xs[ntr].copy(); out = []
    f = lambda X: -np.roll(X, 1)*(np.roll(X, 2)-np.roll(X, -1))-X+F-fn(X)
    for n in range(int(T/dt)):
        a1 = f(X); a2 = f(X+0.5*dt*a1); a3 = f(X+0.5*dt*a2); a4 = f(X+dt*a3); X = X+dt/6*(a1+2*a2+2*a3+a4)
        if not np.all(np.abs(X) < 1e3): return np.array(out), n*dt
        if n % 10 == 0: out.append(X.copy())
    return np.array(out), T
res = {}
for nm, (fn, lab) in clos.items():
    o, te = run_closed(fn); res[nm] = (o, te); print('a-posteriori', nm, 'ran to', te, 'X mean,std', (o.mean(), o.std(), np.abs(o).max()) if len(o) else None, flush=True)
acf = lambda x, L: np.array([np.mean((x[:len(x)-l]-x.mean())*(x[l:]-x.mean()))/x.var() for l in range(L)])
efold = lambda x: next((l*0.05 for l, a in enumerate(acf(x, 400)) if a < np.exp(-1)), None)
print('truth ACF e-folding', efold(Xs[:, 0][::10]))
for nm in res:
    o = res[nm][0]
    if len(o) > 4000: print('stats', nm, 'ACF e-folding', efold(o[:, 0]))
fig, ax = plt.subplots(1, 3, figsize=(10.6, 3.1)); sub = np.random.default_rng(0).choice(len(Xte_.ravel()), 6000, replace=False); xte, ute = Xte_.ravel(), Ute_.ravel(); ax[0].plot(xte[sub], ute[sub], '.', color='0.7', ms=2, label='data (test)'); xg = np.linspace(-10, 17, 200)
for i, nm in enumerate(['deg1', 'deg3', 'deg9s']): ax[0].plot(xg, clos[nm][0](xg), color='rbc'[i], ls=LS[i], label=clos[nm][1])
ax[0].set_xlabel('resolved variable $X_k$'); ax[0].set_ylabel('unresolved forcing $U_k$'); ax[0].legend(fontsize=7, loc='upper left')
bins = np.linspace(-12, 18, 60); ax[1].hist(Xs.ravel(), bins=bins, density=True, histtype='step', color='k', label='truth (two-scale)'); sty = {'none': ('m', LS[1]), 'deg3': ('r', LS[2]), 'nb5': ('b', LS[3]), 'nb5s': ('c', LS[4]), 'deg9s': ('g', LS[5])}
show = []
for nm in sty:
    o, te = res[nm]
    if te >= 2000 and np.abs(o).max() < 100: ax[1].hist(o.ravel(), bins=bins, density=True, histtype='step', color=sty[nm][0], ls=sty[nm][1], label=clos[nm][1]); show.append(nm)
ax[1].set_xlabel('$X_k$'); ax[1].set_ylabel('PDF'); ax[1].legend(fontsize=6, loc='upper left')
tl = np.arange(0, 400)*0.05; ax[2].plot(tl, acf(Xs[:, 0][::10], 400), 'k-', label='truth')
for nm in show: ax[2].plot(tl, acf(res[nm][0][:, 0], 400), color=sty[nm][0], ls=sty[nm][1], label=nm)
ax[2].set_xlabel('time lag'); ax[2].set_ylabel('autocorrelation of $X_k$'); ax[2].legend(fontsize=7); fig.tight_layout(); fs.save(fig, 'ch34_l96')
