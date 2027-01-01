"""ch34 section 1: neural-network basics, backprop check, approximation, init, optimisers, schedules."""
import numpy as np, itertools, figstyle as fs
import matplotlib.pyplot as plt
C, LS = fs.C, fs.LS
rng = np.random.default_rng(0)
relu = lambda z: np.maximum(z, 0)
# ---- activations
from scipy.special import erf
z = np.linspace(-5, 5, 501)
sig = 1/(1+np.exp(-z)); gelu = 0.5*z*(1+erf(z/np.sqrt(2)))
act = [('sigmoid', sig, sig*(1-sig)), ('tanh', np.tanh(z), 1-np.tanh(z)**2), ('ReLU', relu(z), (z > 0)*1.0),
       ('GELU', gelu, 0.5*(1+erf(z/np.sqrt(2)))+z*np.exp(-z**2/2)/np.sqrt(2*np.pi))]
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for i, (n, f, d) in enumerate(act):
    ax[0].plot(z, f, color='kbrc'[i], ls=LS[i], label=n); ax[1].plot(z, d, color='kbrc'[i], ls=LS[i], label=n)
ax[0].set_ylim(-1.3, 3); ax[0].set_xlabel('$z$'); ax[0].set_ylabel('$\\phi(z)$'); ax[0].legend()
ax[1].set_ylim(-0.2, 1.3); ax[1].set_xlabel('$z$'); ax[1].set_ylabel("$\\phi'(z)$")
fig.tight_layout(); fs.save(fig, 'ch34_act')
print('max sigmoid slope', (sig*(1-sig)).max(), 'slope at z=5', (sig*(1-sig))[-1], 'tanh slope at 3', 1-np.tanh(3.)**2)
# ---- XOR
P = np.array([[0, 0], [1, 0], [0, 1], [1, 1]]); y = np.array([0, 1, 1, 0])
best = 0
for w in itertools.product(np.linspace(-2, 2, 41), repeat=3):
    pred = (P@np.array(w[:2])+w[2] > 0).astype(int); best = max(best, (pred == y).mean(), ((1-pred) == y).mean())
print('best linear accuracy XOR', best)
net = lambda X: relu(X[:, 0]+X[:, 1])-2*relu(X[:, 0]+X[:, 1]-1)
print('xor net outputs', net(P))
g = np.linspace(-0.5, 1.5, 201); X1, X2 = np.meshgrid(g, g); out = net(np.c_[X1.ravel(), X2.ravel()]).reshape(X1.shape)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
for a in ax:
    a.scatter(*P[y == 0].T, c='b', marker='o', s=50, label='class 0', zorder=3); a.scatter(*P[y == 1].T, c='r', marker='s', s=50, label='class 1', zorder=3)
    a.set_xlabel('$x_1$'); a.set_ylabel('$x_2$'); a.set_xlim(-0.5, 1.5); a.set_ylim(-0.5, 1.5)
xs = np.array([-0.5, 1.5]); ax[0].plot(xs, 0.5-0.0*xs+0.0, 'k--'); ax[0].plot(xs, 1.0-xs+0.25, 'k:'); ax[0].legend(loc='upper right', fontsize=8)
ax[0].text(-0.45, -0.4, 'any line: at most 3 of 4 correct', fontsize=8)
cs = ax[1].contourf(X1, X2, out, levels=[-1, 0.5, 3], colors=['#cfe0ff', '#ffd0d0'], alpha=0.8); ax[1].contour(X1, X2, out, levels=[0.5], colors='k')
fig.tight_layout(); fs.save(fig, 'ch34_xor')
# ---- backprop gradient check, 3-4-1 tanh MLP
def mlp_loss(th, X, t):
    W1 = th[:12].reshape(4, 3); b1 = th[12:16]; w2 = th[16:20]; b2 = th[20]
    h = np.tanh(X@W1.T+b1); yv = h@w2+b2; return 0.5*np.mean((yv-t)**2)
def mlp_grad(th, X, t):
    W1 = th[:12].reshape(4, 3); b1 = th[12:16]; w2 = th[16:20]; b2 = th[20]
    h = np.tanh(X@W1.T+b1); yv = h@w2+b2; n = len(t)
    dy = (yv-t)/n; gw2 = h.T@dy; gb2 = dy.sum(); dh = np.outer(dy, w2)*(1-h**2)
    return np.r_[(dh.T@X).ravel(), dh.sum(0), gw2, gb2]
X = rng.normal(size=(20, 3)); t = np.sin(X[:, 0])+0.5*X[:, 1]; th = rng.normal(size=21)*0.5
ga = mlp_grad(th, X, t); eps = 10.0**np.arange(-12, 0, 0.5); err = []
for e in eps:
    gn = np.array([(mlp_loss(th+e*np.eye(21)[i], X, t)-mlp_loss(th-e*np.eye(21)[i], X, t))/(2*e) for i in range(21)])
    err.append(np.linalg.norm(gn-ga)/np.linalg.norm(ga))
err = np.array(err); print('gradcheck min err', err.min(), 'at eps', eps[err.argmin()], 'err at 1e-12', err[0], 'at 0.1', err[eps > 0.09][0])
fig, ax = plt.subplots(figsize=(4.6, 3.1)); ax.loglog(eps, err, 'k-o', ms=3); ax.set_xlabel('step $\\epsilon$ of the central difference'); ax.set_ylabel('relative error vs. backprop')
fig.tight_layout(); fs.save(fig, 'ch34_gradcheck')
# worked 1-1-1 example numbers
x0, tt, w1, w2 = 1.0, 0.5, 0.5, -1.0
zz = w1*x0; h = np.tanh(zz); yy = w2*h; L = 0.5*(yy-tt)**2
dy = yy-tt; gw2 = dy*h; dh = dy*w2; dz = dh*(1-h**2); gw1 = dz*x0
print('worked: z,h,y,L', zz, h, yy, L, 'dy', dy, 'gw2', gw2, 'dh', dh, 'dz', dz, 'gw1', gw1)
f = lambda a, b: 0.5*(b*np.tanh(a*x0)-tt)**2; e = 1e-6
print('fd', (f(w1+e, w2)-f(w1-e, w2))/(2*e), (f(w1, w2+e)-f(w1, w2-e))/(2*e))
# ---- universal approximation: ReLU interpolant, and tent-map depth
fig, ax = plt.subplots(1, 3, figsize=(10.2, 3.0)); xx = np.linspace(0, 1, 2001); ft = lambda x: np.sin(2*np.pi*x)
Ns = [2, 4, 8, 16, 32, 64, 128]; errs = []
for N in Ns:
    kn = np.linspace(0, 1, N+1); sl = np.diff(ft(kn))/np.diff(kn); c = np.r_[sl[0], np.diff(sl)]
    fN = ft(0)+sum(c[j]*relu(xx-kn[j]) for j in range(N)); errs.append(np.abs(fN-ft(xx)).max())
    if N in (4, 8): ax[0].plot(xx, fN, color={4: 'r', 8: 'b'}[N], ls={4: '--', 8: '-.'}[N], label=f'$N={N}$ ReLU units')
ax[0].plot(xx, ft(xx), 'k-', label='target $\\sin 2\\pi x$'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$f(x)$'); ax[0].legend(fontsize=8, loc='lower left')
Ns = np.array(Ns); errs = np.array(errs); print('uat errs', dict(zip(Ns, errs.round(5))), 'rate', np.polyfit(np.log(Ns[2:]), np.log(errs[2:]), 1)[0], 'bound (2pi)^2/(8N^2) at 8', (2*np.pi)**2/(8*64))
ax[1].loglog(Ns, errs, 'ko-', label='max error'); ax[1].loglog(Ns, (2*np.pi)**2/(8*Ns**2), 'r--', label='$(2\\pi)^2/(8N^2)$'); ax[1].set_xlabel('number of ReLU units $N$'); ax[1].set_ylabel('max error'); ax[1].legend()
tent = lambda x: 2*np.minimum(x, 1-x); u = xx.copy()
for k in range(1, 5):
    u = tent(u); ax[2].plot(xx, u+1.15*(k-1)*0, color='kbrc'[k-1], ls=LS[k-1], label=f'$k={k}$ ({2*k} units, {2**k} linear pieces)')
ax[2].set_xlabel('$x$'); ax[2].set_ylabel('$g^{(k)}(x)$'); ax[2].legend(fontsize=7, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=2)
fig.tight_layout(); fs.save(fig, 'ch34_uat')
# ---- initialisation: rms of activation vs depth
n, L, B = 512, 50, 1000; x0 = rng.normal(size=(B, n))
def run(phi, sw):
    h = x0; r = [h.std()]
    for l in range(L):
        W = rng.normal(size=(n, n))*sw(n); h = phi(h@W); r.append(np.sqrt((h**2).mean()))
    return np.array(r)
cases = [('tanh, $\\sigma_w=0.01$', run(np.tanh, lambda n: 0.01)), ('tanh, $\\sigma_w=1$', run(np.tanh, lambda n: 1.0)), ('tanh, Xavier $1/\\sqrt{n}$', run(np.tanh, lambda n: n**-0.5)),
         ('ReLU, $1/\\sqrt{n}$', run(relu, lambda n: n**-0.5)), ('ReLU, He $\\sqrt{2/n}$', run(relu, lambda n: (2/n)**0.5))]
fig, ax = plt.subplots(figsize=(5.2, 3.3))
for i, (nm, r) in enumerate(cases): ax.semilogy(r, color='kbrcm'[i], ls=LS[i], label=nm); print('init', nm, 'rms at L=10,50', r[10], r[50])
ax.set_xlabel('layer $\\ell$'); ax.set_ylabel('rms of activations $\\sqrt{\\langle h^2\\rangle}$'); ax.set_ylim(1e-30, 1e14); ax.legend(fontsize=8, loc='upper right'); fig.tight_layout(); fs.save(fig, 'ch34_init')
# ---- optimisers on ill-conditioned quadratic
lam = np.array([1.0, 100.0]); grad = lambda p: lam*p; f = lambda p: 0.5*(lam*p**2).sum(); p0 = np.array([10.0, 1.0]); K = 300
def gd(lr, T):
    p = p0.copy(); tr = [p.copy()]
    for _ in range(T): p = p-lr*grad(p); tr.append(p.copy())
    return np.array(tr)
def hb(lr, b, T):
    p = p0.copy(); v = 0*p; tr = [p.copy()]
    for _ in range(T): v = b*v+grad(p); p = p-lr*v; tr.append(p.copy())
    return np.array(tr)
def adam(lr, T, b1=0.9, b2=0.999, e=1e-8):
    p = p0.copy(); m = 0*p; v = 0*p; tr = [p.copy()]
    for t in range(1, T+1):
        g = grad(p); m = b1*m+(1-b1)*g; v = b2*v+(1-b2)*g*g; p = p-lr*(m/(1-b1**t))/(np.sqrt(v/(1-b2**t))+e); tr.append(p.copy())
    return np.array(tr)
mu, Lm = 1.0, 100.0; kap = Lm/mu; lrh = 4/(np.sqrt(Lm)+np.sqrt(mu))**2; bh = ((np.sqrt(kap)-1)/(np.sqrt(kap)+1))**2
runs = [('GD, $\\eta=0.019$', gd(0.019, K)), (f'momentum, $\\eta={lrh:.3f}$, $\\beta={bh:.2f}$', hb(lrh, bh, K)), ('Adam, $\\eta=0.3$', adam(0.3, K))]
print('lr_h, beta_h', lrh, bh, 'GD factor', (kap-1)/(kap+1), 'HB factor', (np.sqrt(kap)-1)/(np.sqrt(kap)+1))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.2)); gg = np.linspace(-11, 11, 200); hh = np.linspace(-3, 3, 200); G1, G2 = np.meshgrid(gg, hh)
ax[0].contour(G1, G2, 0.5*(lam[0]*G1**2+lam[1]*G2**2), levels=[1, 5, 20, 60], colors='0.7', linewidths=0.7)
for i, (nm, tr) in enumerate(runs):
    ax[0].plot(tr[:40, 0], tr[:40, 1], color='rbc'[i], ls=LS[i], lw=1.0, marker='.', ms=2); ax[1].semilogy([f(p)+1e-30 for p in tr], color='rbc'[i], ls=LS[i], label=nm)
    thr = next((k for k, p in enumerate(tr) if f(p) < 1e-6*f(p0)), None); print('iters to 1e-6 loss', nm, thr)
ax[0].set_xlabel('$\\theta_1$ (soft direction, $\\lambda=1$)'); ax[0].set_ylabel('$\\theta_2$ (stiff direction, $\\lambda=100$)'); ax[0].set_xlim(-11, 11); ax[0].set_ylim(-3, 3)
ax[1].set_xlabel('iteration'); ax[1].set_ylabel('loss $f(\\theta)$'); ax[1].set_ylim(1e-12, 1e3); ax[1].legend(fontsize=7, loc='lower left'); fig.tight_layout(); fs.save(fig, 'ch34_opt')
# ---- schedules and noise floor
T = 4000; lam_, sg, eta0 = 1.0, 1.0, 0.2
def sched(kind, t):
    if kind == 'const': return eta0
    if kind == 'step': return eta0*(0.1**(t//1000))
    if kind == 'cos': return 0.5*eta0*(1+np.cos(np.pi*t/T))
    if kind == 'warm': return eta0*min(1, (t+1)/200)
def loss_curve(kind, nrep=2000):
    x = np.ones(nrep); out = []
    for t in range(T):
        out.append(0.5*lam_*np.mean(x**2)); x = x-sched(kind, t)*(lam_*x+sg*rng.normal(size=nrep))
    return np.array(out)
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.1)); tt_ = np.arange(T)
for i, k in enumerate(['const', 'step', 'cos']):
    ax[0].plot(tt_, [sched(k, t) for t in tt_], color='krb'[i], ls=LS[i], label={'const': 'constant', 'step': 'step decay', 'cos': 'cosine'}[k])
    lc = loss_curve(k); ax[1].semilogy(tt_, lc, color='krb'[i], ls=LS[i], lw=1.0); print('sched', k, 'final loss', lc[-1], 'mean last 300', lc[-300:].mean())
fl = 0.5*lam_*eta0*sg**2/(lam_*(2-eta0*lam_)); ax[1].axhline(fl, color='0.5', ls=':'); print('theory floor const', fl)
ax[0].set_xlabel('step $t$'); ax[0].set_ylabel('learning rate $\\eta_t$'); ax[0].legend(fontsize=8); ax[1].set_xlabel('step $t$'); ax[1].set_ylabel('expected loss $\\langle f\\rangle$'); fig.tight_layout(); fs.save(fig, 'ch34_sched')
# layer norm number
v = np.array([2.0, -1.0, 0.0, 5.0]); print('layernorm', (v-v.mean())/np.sqrt(v.var()+1e-5), v.mean(), v.var())
