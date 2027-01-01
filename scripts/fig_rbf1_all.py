"""Figures and numbers for notes/onenote/rbf1.tex (RBF / pseudospectral questions, ch32). Run time < 1 min."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
C = fs.C; LS = fs.LS
rng = np.random.default_rng(0)
def K(name, r, e):
    if name == 'ga': return np.exp(-(e*r)**2)
    if name == 'mq': return np.sqrt(1+(e*r)**2)
    if name == 'imq': return 1/np.sqrt(1+(e*r)**2)
    if name == 'r3': return r**3
def dK(name, dx, e):
    r = np.abs(dx)
    if name == 'ga': return -2*e**2*dx*np.exp(-(e*r)**2)
    if name == 'mq': return e**2*dx/np.sqrt(1+(e*r)**2)
    if name == 'imq': return -e**2*dx*(1+(e*r)**2)**-1.5
    if name == 'r3': return 3*r*dx
def slv(A, B):
    try: return np.linalg.solve(A, B)
    except np.linalg.LinAlgError: return np.linalg.lstsq(A, B, rcond=None)[0]
def dm(name, x, e, m=-1):
    """1-D RBF differentiation matrix D = [B dP] M^-1 (optionally with polynomial degree m)."""
    dx = x[:, None]-x[None]; N = len(x); A = K(name, np.abs(dx), e); B = dK(name, dx, e)
    if m < 0: return slv(A.T, B.T).T, np.linalg.cond(A)
    P = np.vander(x, m+1, increasing=True); dP = np.zeros_like(P)
    for k in range(1, m+1): dP[:, k] = k*x**(k-1)
    M = np.block([[A, P], [P.T, np.zeros((m+1, m+1))]])
    return np.linalg.solve(M.T, np.hstack([B, dP]).T).T[:, :N], np.linalg.cond(A)
def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N); c = np.hstack([2, np.ones(N-1), 2])*(-1)**np.arange(N+1)
    X = np.tile(x, (N+1, 1)).T; dX = X-X.T; D = np.outer(c, 1/c)/(dX+np.eye(N+1)); return D-np.diag(D.sum(1)), x
f = lambda x: np.exp(np.sin(2*x)); df = lambda x: 2*np.cos(2*x)*np.exp(np.sin(2*x))
def P(*a): print(*a, flush=True)

# ---------- Fig 1: spectral accuracy ----------
P('== FIG1 spectral accuracy')
runge = lambda x: 1/(1+25*x**2); xf = np.linspace(-1, 1, 4001)
Ns = np.arange(4, 61, 2); e_eq = []; e_ch = []
for N in Ns:
    xe = np.linspace(-1, 1, N+1); xc = np.cos(np.pi*np.arange(N+1)/N)
    for xn, store in ((xe, e_eq), (xc, e_ch)):
        if xn is xc:  # barycentric is more stable
            wb = (-1.0)**np.arange(N+1); wb[[0, -1]] *= .5
            d = xf[:, None]-xn[None]; d[d == 0] = 1e-16; p = (wb/d*runge(xn)).sum(1)/(wb/d).sum(1)
        else:
            wb = np.array([(-1.0)**j*__import__('math').comb(N, j)/__import__('math').comb(N, N//2) for j in range(N+1)])
            d = xf[:, None]-xn[None]; d[d == 0] = 1e-16; p = (wb/d*runge(xn)).sum(1)/(wb/d).sum(1)
        store.append(np.abs(p-runge(xf)).max())
P('Runge interpolation N=10,20,40: equispaced', ['%.2e' % e_eq[list(Ns).index(n)] for n in (10, 20, 40)], 'Chebyshev', ['%.2e' % e_ch[list(Ns).index(n)] for n in (10, 20, 40)])
fns = {'$\\mathrm{e}^{\\sin 2x}$ (entire)': (f, df), '$1/(1+25x^2)$ (poles at $\\pm0.2\\mathrm{i}$)': (runge, lambda x: -50*x/(1+25*x**2)**2),
       '$|x|^3$ ($C^2$ only)': (lambda x: np.abs(x)**3, lambda x: 3*x*np.abs(x))}
Nd = np.array([4, 8, 12, 16, 24, 32, 48, 64, 96]); errs = {k: [] for k in fns}; fd2 = []
for N in Nd:
    D, x = cheb(N)
    for k, (g, dg) in fns.items(): errs[k].append(np.abs(D@g(x)-dg(x)).max())
    xu = np.linspace(-1, 1, N+1); h = xu[1]-xu[0]; u = f(xu); fd2.append(np.abs((u[2:]-u[:-2])/(2*h)-df(xu[1:-1])).max())
for k in errs: P(k, ['%d:%.1e' % (n, v) for n, v in zip(Nd, errs[k])])
P('FD2 on e^{sin2x}', ['%d:%.1e' % (n, v) for n, v in zip(Nd, fd2)])
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
ax[0].semilogy(Ns, e_eq, C['r']+LS[1]); ax[0].semilogy(Ns, e_ch, C['k']+LS[0])
ax[0].set_xlabel('polynomial degree $N$'); ax[0].set_ylabel('max interpolation error'); ax[0].legend(['equispaced nodes', 'Chebyshev nodes'], loc='center right')
for i, (k, v) in enumerate(errs.items()): ax[1].loglog(Nd, v, color='krb'[i], ls=LS[i], marker='os^'[i], ms=3.5, label=k)
ax[1].loglog(Nd, fd2, color='m', ls=LS[3], marker='d', ms=3.5, label='2nd-order FD, $\\mathrm{e}^{\\sin 2x}$')
ax[1].set_xlabel('number of intervals $N$'); ax[1].set_ylabel('max error of $\\mathrm{d}u/\\mathrm{d}x$'); ax[1].set_ylim(1e-15, 10); ax[1].legend(fontsize=7, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch32_rbf1_spectral', params=dict(f='Runge and e^sin2x'))

# ---------- Fig 2: kernels and basis ----------
P('== FIG2 kernels/basis')
r = np.linspace(0, 3, 400); fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1))
for i, (nm, lab) in enumerate((('ga', 'Gaussian'), ('mq', 'multiquadric'), ('imq', 'inverse multiquadric'))):
    ax[0].plot(r, K(nm, r, 1), color='krb'[i], ls=LS[i], label=lab+', $\\varepsilon=1$')
    ax[0].plot(r, K(nm, r, 3), color='krb'[i], ls=LS[i], lw=0.8, alpha=.6)
ax[0].set_ylim(0, 3); ax[0].set_xlabel('$r=\\|x-x_j\\|$ (thin curves: $\\varepsilon=3$)'); ax[0].set_ylabel('$\\phi(r)$'); ax[0].legend(fontsize=7, loc='center', bbox_to_anchor=(0.62, 0.62))
xn = np.linspace(-1, 1, 7); fx = lambda x: np.sin(2.5*x)+0.3*x; ee = 2.0
A = K('ga', np.abs(xn[:, None]-xn[None]), ee); lam = np.linalg.solve(A, fx(xn)); xx = np.linspace(-1, 1, 400)
B = K('ga', np.abs(xx[:, None]-xn[None]), ee)*lam
for j in range(7): ax[1].plot(xx, B[:, j], color='0.6', lw=0.8)
ax[1].plot(xx, B.sum(1), 'k-', label='sum $s(x)$'); ax[1].plot(xx, fx(xx), 'r--', label='target $u(x)$'); ax[1].plot(xn, fx(xn), 'bo', ms=4, label='nodes')
ax[1].set_xlabel('$x$'); ax[1].set_ylabel('$\\lambda_j\\phi(|x-x_j|)$'); ax[1].legend(fontsize=7)
P('lambda_j (N=7, Gaussian eps=2):', np.round(lam, 3), 'cond', '%.1e' % np.linalg.cond(A), 'max err', '%.2e' % np.abs(B.sum(1)-fx(xx)).max())
fig.tight_layout(); fs.save(fig, 'ch32_rbf1_kernels', params=dict(eps=ee))

# ---------- Fig 3: shape parameter ----------
P('== FIG3 shape parameter')
x = np.linspace(-1, 1, 20); ev = np.logspace(-1.3, 1.1, 60); R = {}
for nm in ('ga', 'mq'):
    er, cn, ei = [], [], []
    for e in ev:
        D, c = dm(nm, x, e); er.append(np.abs(D@f(x)-df(x)).max()); cn.append(c)
        dxx = x[:, None]-x[None]; A = K(nm, np.abs(dxx), e); xf2 = np.linspace(-1, 1, 500); lam = slv(A, f(x))
        ei.append(np.abs(K(nm, np.abs(xf2[:, None]-x[None]), e)@lam-f(xf2)).max())
    R[nm] = (np.array(er), np.array(cn), np.array(ei))
    k = np.argmin(R[nm][0]); P(nm, 'N=20 best eps for derivative %.2f err %.1e cond %.1e' % (ev[k], R[nm][0][k], R[nm][1][k]), '| best for interpolation eps %.2f err %.1e' % (ev[np.argmin(R[nm][2])], R[nm][2].min()))
for e0 in (0.1, 0.5, 1, 2, 3, 5, 8):
    i = np.argmin(abs(ev-e0)); P(' eps~%.2f ga: err %.1e cond %.0e | mq: err %.1e cond %.0e' % (ev[i], R['ga'][0][i], R['ga'][1][i], R['mq'][0][i], R['mq'][1][i]))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1))
ax[0].loglog(ev, R['ga'][0], 'k-', label='Gaussian'); ax[0].loglog(ev, R['mq'][0], 'r--', label='multiquadric')
ax[0].axhline(2.2e-16, color='b', ls=':', lw=0.8); ax[0].text(0.06, 4e-16, 'machine precision', fontsize=7, color='b')
ax[0].set_xlabel('shape parameter $\\varepsilon$'); ax[0].set_ylabel('max error of $\\mathrm{d}u/\\mathrm{d}x$'); ax[0].legend(fontsize=8)
ax[1].loglog(ev, R['ga'][1], 'k-', label='Gaussian'); ax[1].loglog(ev, R['mq'][1], 'r--', label='multiquadric'); ax[1].axhline(1e16, color='b', ls=':', lw=0.8)
ax[1].text(0.06, 2e16, '$1/\\epsilon_{\\rm mach}$', fontsize=8, color='b'); ax[1].set_xlabel('shape parameter $\\varepsilon$'); ax[1].set_ylabel('condition number of $A$'); ax[1].legend(fontsize=8, loc='upper right')
fig.tight_layout(); fs.save(fig, 'ch32_rbf1_epsilon', params=dict(N=20))

# ---------- Fig 4: convergence with N ----------
P('== FIG4 convergence')
Nl = np.array([6, 8, 10, 14, 20, 28, 40, 56, 80, 112]); res = {k: [] for k in ('ga', 'mq', 'r3', 'r3int', 'cheb')}
for N in Nl:
    x = np.linspace(-1, 1, N)
    for nm, e in (('ga', 1.0), ('mq', 1.0)):
        D, _ = dm(nm, x, e); res[nm].append(np.abs(D@f(x)-df(x)).max())
    D, _ = dm('r3', x, 1, 3); er = np.abs(D@f(x)-df(x)); res['r3'].append(er.max()); res['r3int'].append(er[np.abs(x) < .5].max())
    Dc, xc = cheb(N-1); res['cheb'].append(np.abs(Dc@f(xc)-df(xc)).max())
for k in res: P(k, ['%d:%.1e' % (n, v) for n, v in zip(Nl, res[k])])
sl = lambda a, b: -np.polyfit(np.log(Nl[a:b]), np.log(res['r3'][a:b]), 1)[0]
P('r3 max slope N>=20: %.2f ; interior slope: %.2f' % (sl(4, 10), -np.polyfit(np.log(Nl[4:10]), np.log(res['r3int'][4:10]), 1)[0]))
fig, ax = plt.subplots(figsize=(5.2, 3.3))
for i, (k, lab) in enumerate((('ga', 'Gaussian, $\\varepsilon=1$'), ('mq', 'multiquadric, $\\varepsilon=1$'), ('r3', '$r^3$ + cubic poly, max error'), ('r3int', '$r^3$ + cubic poly, $|x|<0.5$'), ('cheb', 'Chebyshev polynomial (reference)'))):
    ax.loglog(Nl, res[k], color='krbcm'[i], ls=LS[i], marker='osd^v'[i], ms=3.5, label=lab)
ax.set_xlabel('number of nodes $N$'); ax.set_ylabel('max error of $\\mathrm{d}u/\\mathrm{d}x$'); ax.set_ylim(1e-14, 10); ax.legend(fontsize=7, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch32_rbf1_convergence', params=dict(f='exp(sin 2x)'))

# ---------- Q19: N needed vs feature width ----------
P('== needed N vs bump width (error of interpolation < 1e-4 , Gaussian bump exp(-(x/w)^2))')
for w in (0.5, 0.25, 0.125):
    g = lambda x: np.exp(-(x/w)**2); xf2 = np.linspace(-1, 1, 801)
    nc = next(N for N in range(4, 400) if (lambda xc: np.abs(np.polynomial.chebyshev.Chebyshev.interpolate(g, N)(xf2)-g(xf2)).max())(0) < 1e-4)
    nr = None
    for N in range(6, 120, 2):
        x = np.linspace(-1, 1, N); best = 9
        for e in np.arange(1, 40, 1.0):
            A = K('ga', np.abs(x[:, None]-x[None]), e)
            try: lam = np.linalg.solve(A, g(x))
            except Exception: continue
            best = min(best, np.abs(K('ga', np.abs(xf2[:, None]-x[None]), e)@lam-g(xf2)).max())
        if best < 1e-4: nr = N; break
    P('w=%.3f: Chebyshev degree %d, Gaussian RBF (best eps on grid 1..39) N=%s' % (w, nc, nr))

# ---------- Fig 5: norms ----------
P('== FIG5 norms')
nrm = {'2': lambda d: np.sqrt((d**2).sum(-1)), '1': lambda d: np.abs(d).sum(-1), 'inf': lambda d: np.abs(d).max(-1)}
fg = lambda p: np.exp(-3*((p[..., 0]-.2)**2+(p[..., 1]+.1)**2))*np.cos(2*p[..., 0]); g1 = np.linspace(0, 1, 41); T = np.array(np.meshgrid(g1, g1)).reshape(2, -1).T
def interp2(p, n, e):
    A = np.exp(-(e*nrm[n](p[:, None]-p[None]))**2); lam = np.linalg.solve(A, fg(p))
    return np.abs(np.exp(-(e*nrm[n](T[:, None]-p[None]))**2)@lam-fg(T)).max()
ms = (4, 6, 8, 10, 12, 14); E = {n: [] for n in nrm}
for n in nrm:
    for m in ms:
        p = np.array(np.meshgrid(np.linspace(0, 1, m), np.linspace(0, 1, m))).reshape(2, -1).T; E[n].append(interp2(p, n, 3.0))
    P('norm', n, ['%d:%.1e' % (m*m, v) for m, v in zip(ms, E[n])])
for n in nrm:
    out = []
    for N in (10, 50):
        mn = []
        for t in range(20):
            p = rng.random((N, 2)); mn.append(np.linalg.eigvalsh(np.exp(-(3*nrm[n](p[:, None]-p[None]))**2)).min())
        out.append('N=%d min eig over 20 trials %.1e' % (N, min(mn)))
    P('Gaussian exp(-(3 r)^2) norm', n, out)
for n in nrm:
    out = []
    for N in (10, 50):
        mn = []
        for t in range(20):
            p = rng.random((N, 2)); mn.append(np.linalg.eigvalsh(np.exp(-3*nrm[n](p[:, None]-p[None]))).min())
        out.append('N=%d %.1e' % (N, min(mn)))
    P('exponential exp(-3 r) norm', n, out)
fig, ax = plt.subplots(1, 4, figsize=(9.6, 2.6), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.35]))
gg = np.linspace(-1, 1, 201); XY = np.stack(np.meshgrid(gg, gg), -1)
for i, (n, lab) in enumerate((('2', '$\\|\\cdot\\|_2$'), ('1', '$\\|\\cdot\\|_1$'), ('inf', '$\\|\\cdot\\|_\\infty$'))):
    ax[i].contour(gg, gg, np.exp(-(2*nrm[n](XY))**2), levels=[.05, .2, .4, .6, .8], colors='k', linewidths=.8); ax[i].set_aspect('equal'); ax[i].set_xlabel('$x$, contours of '+lab)
ax[0].set_ylabel('$y$')
for i, n in enumerate(('2', '1', 'inf')): ax[3].semilogy([m*m for m in ms], E[n], color='krb'[i], ls=LS[i], marker='osd'[i], ms=3.5, label={'2': '2-norm', '1': '1-norm', 'inf': '$\\infty$-norm'}[n])
ax[3].set_xlabel('number of nodes $N$'); ax[3].set_ylabel('max interpolation error'); ax[3].legend(fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch32_rbf1_norms', params=dict(eps=3))

# ---------- Fig 6: divergence-free ----------
P('== FIG6 divergence-free kernel')
e = 1.5
def phi_d(x, y):
    p = np.exp(-e**2*(x**2+y**2)); px = -2*e**2*x*p; py = -2*e**2*y*p
    pxx = (-2*e**2+4*e**4*x**2)*p; pyy = (-2*e**2+4*e**4*y**2)*p; pxy = 4*e**4*x*y*p; return p, px, py, pxx, pyy, pxy
def field(X, Y, cents, cs):
    u = np.zeros_like(X); v = np.zeros_like(X); psi = np.zeros_like(X)
    for (a, b), (c1, c2) in zip(cents, cs):
        p, px, py, pxx, pyy, pxy = phi_d(X-a, Y-b); u += c1*pyy-c2*pxy; v += -c1*pxy+c2*pxx; psi += c1*py-c2*px
    return u, v, psi
cents = [(-0.8, 0.0), (0.8, 0.2), (0.0, -0.9)]; cs = [(1.0, 0.0), (-0.6, 0.8), (0.5, 0.5)]
h = 1e-5; Xr, Yr = rng.uniform(-1.5, 1.5, 2000), rng.uniform(-1.5, 1.5, 2000)
div = ((field(Xr+h, Yr, cents, cs)[0]-field(Xr-h, Yr, cents, cs)[0])+(field(Xr, Yr+h, cents, cs)[1]-field(Xr, Yr-h, cents, cs)[1]))/(2*h)
um = np.sqrt(field(Xr, Yr, cents, cs)[0]**2+field(Xr, Yr, cents, cs)[1]**2).max()
P('max |div u| over 2000 random points: %.1e (FD, h=1e-5), max |u| = %.2f' % (np.abs(div).max(), um))
# compare: scalar Gaussian bumps with same coefficients are NOT divergence-free
gg = np.linspace(-2, 2, 60); X, Y = np.meshgrid(gg, gg); U, V, PSI = field(X, Y, cents, cs)
fig, ax = plt.subplots(figsize=(4.4, 3.8)); ax.streamplot(X, Y, U, V, color='k', linewidth=.6, density=1.5, arrowsize=.7)
ax.plot(*zip(*cents), 'r*', ms=8); ax.set_aspect('equal'); ax.set_xlabel('$x$'); ax.set_ylabel('$y$'); fig.tight_layout(); fs.save(fig, 'ch32_rbf1_divfree', params=dict(eps=e))

# ---------- Fig 7: mesh deformation (FSI) ----------
P('== FIG7 RBF mesh deformation')
Rs = 3.0; wl = lambda r: np.maximum(1-r/Rs, 0)**4*(4*r/Rs+1)
th = np.linspace(0, 2*np.pi, 48, endpoint=False)
inner = 0.5*np.stack([np.cos(th), np.sin(th)], 1); outer = 4*np.stack([np.cos(th), np.sin(th)], 1)
bnd = np.vstack([inner, outer]); d = np.zeros_like(bnd); ang = 0.6; Rot = np.array([[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]])
d[:48] = (inner@Rot.T+np.array([1.0, 0.35]))-inner
A = wl(np.sqrt(((bnd[:, None]-bnd[None])**2).sum(-1))); lam = np.linalg.solve(A, d)
nr_, nt_ = 14, 48; rr = 0.5+3.5*np.linspace(0, 1, nr_)**1.6; Mx = np.array([[rr[i]*np.cos(th[j]), rr[i]*np.sin(th[j])] for i in range(nr_) for j in range(nt_)])
disp = wl(np.sqrt(((Mx[:, None]-bnd[None])**2).sum(-1)))@lam; Mn = Mx+disp
def areas(M):
    Q = M.reshape(nr_, nt_, 2); a = []
    for i in range(nr_-1):
        for j in range(nt_):
            p = [Q[i, j], Q[i, (j+1) % nt_], Q[i+1, (j+1) % nt_], Q[i+1, j]]; a.append(0.5*sum(p[k][0]*p[(k+1) % 4][1]-p[(k+1) % 4][0]*p[k][1] for k in range(4)))
    return np.array(a)
a0, a1 = areas(Mx), areas(Mn); P('cells %d; no cell inverted (area keeps its sign): %s; area ratio after/before range %.2f..%.2f' % (len(a0), bool((a1*a0 > 0).all()), (a1/a0).min(), (a1/a0).max()))
P('boundary check: inner-circle displacement error %.1e, outer displacement max %.1e' % (np.abs(wl(np.sqrt(((inner[:, None]-bnd[None])**2).sum(-1)))@lam-d[:48]).max(), np.abs(disp.reshape(nr_, nt_, 2)[-1]).max()))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.6))
for a_, M, t in ((ax[0], Mx, 'before'), (ax[1], Mn, 'after')):
    Q = M.reshape(nr_, nt_, 2)
    for i in range(nr_): a_.plot(*np.vstack([Q[i], Q[i, :1]]).T, 'k-', lw=.5)
    for j in range(nt_): a_.plot(*Q[:, j].T, 'k-', lw=.5)
    a_.set_aspect('equal'); a_.set_xlim(-4.3, 4.3); a_.set_ylim(-4.3, 4.3); a_.set_xlabel('$x$'); a_.set_ylabel('$y$')
ax[1].plot(*np.vstack([inner@Rot.T+np.array([1.0, 0.35]), (inner@Rot.T+np.array([1.0, 0.35]))[:1]]).T, 'r-', lw=1.6)
ax[0].plot(*np.vstack([inner, inner[:1]]).T, 'r-', lw=1.6)
fig.tight_layout(); fs.save(fig, 'ch32_rbf1_meshdef', params=dict(R=Rs))

# ---------- Fig 8: node distortion (Barba question) ----------
P('== FIG8 node distortion')
f2 = lambda x: np.exp(-8*x**2); xt = np.linspace(-1, 1, 2001); e = 6.0; N = 21; xs = np.linspace(-1, 1, N); rowsB = []
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); als = (0, 0.6, 0.9)
for i, a in enumerate((0, 0.3, 0.6, 0.8, 0.9, 0.95)):
    y = xs+a*np.sin(np.pi*xs)/np.pi; A = K('ga', np.abs(y[:, None]-y[None]), e); lam = np.linalg.solve(A, f2(y)); s = K('ga', np.abs(xt[:, None]-y[None]), e)@lam
    err = np.abs(s-f2(xt)); rowsB.append((a, np.diff(y).max(), np.diff(y).min(), err.max(), np.linalg.cond(A))); 
    if a in als: ax[0].semilogy(xt, err+1e-17, color='krb'[als.index(a)], ls=LS[als.index(a)], label='$a=%.1f$' % a)
    P('a=%.2f max gap %.3f min gap %.3f max err %.1e cond %.1e' % rowsB[-1])
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('interpolation error $|s-u|$'); ax[0].legend(fontsize=8); ax[0].set_ylim(1e-10, 1)
ax[1].semilogy([r_[1] for r_ in rowsB], [r_[3] for r_ in rowsB], 'ko-', ms=4); ax[1].set_xlabel('largest gap between nodes'); ax[1].set_ylabel('max interpolation error')
fig.tight_layout(); fs.save(fig, 'ch32_rbf1_distort', params=dict(eps=e, N=N))

# ---------- Fig 9: trial space / rank ----------
P('== FIG9 singular values')
x = np.linspace(-1, 1, 20); fig, ax = plt.subplots(figsize=(5.2, 3.2))
for i, e in enumerate((0.5, 1, 3)):
    s = np.linalg.svd(K('ga', np.abs(x[:, None]-x[None]), e), compute_uv=False); ax.semilogy(np.arange(1, 21), s, color='krb'[i], ls=LS[i], marker='osd'[i], ms=3.5, label='$\\varepsilon=%g$' % e)
    P('eps', e, 'numerical rank (s>1e-13 s1):', (s > 1e-13*s[0]).sum(), 'cond %.1e' % (s[0]/s[-1]))
ax.axhline(2.2e-16*17, color='0.5', ls=':', lw=.8); ax.set_xlabel('index $k$'); ax.set_xticks(range(0, 21, 4)); ax.set_ylabel('singular value $\\sigma_k$ of $A$'); ax.legend(fontsize=8); ax.set_ylim(1e-18, 100)
fig.tight_layout(); fs.save(fig, 'ch32_rbf1_svals', params=dict(N=20))

# ---------- numbers without figures ----------
P('== RBF-FD orders (1-D, PHS r^3 + poly degree m, 7 perturbed nodes, first derivative at centre)')
g = lambda x: np.sin(x+0.3); dg = lambda x: np.cos(x+0.3)
def fdw(xn, x0, m, order=1):
    n = len(xn); A = np.abs(xn[:, None]-xn[None])**3; Pm = np.vander(xn-x0, m+1, increasing=True); M = np.block([[A, Pm], [Pm.T, np.zeros((m+1, m+1))]])
    rhs = np.hstack([3*np.abs(x0-xn)*(x0-xn), [0, 1]+[0]*(m-1)]) if order == 1 else None
    return np.linalg.solve(M, rhs)[:n]
hs = np.array([0.4, 0.2, 0.1, 0.05])
for m in (1, 2, 3, 4, 5):
    er = []
    for h in hs:
        ee = []
        for t in range(30):
            xn = h*np.arange(-3, 4)+0.2*h*(rng.random(7)-.5); xn[3] = 0.0
            ee.append(abs(fdw(xn, 0.0, m)@g(xn)-dg(0.0)))
        er.append(np.median(ee))
    P('m=%d errors' % m, ['%.1e' % v for v in er], 'slope %.2f' % -np.polyfit(np.log(hs), np.log(er), 1)[0] * -1 if False else 'slope %.2f' % np.polyfit(np.log(hs), np.log(er), 1)[0])
P('== heat equation space-time Chebyshev')
nu = 0.1; Tm = 2.0
for Nx, Nt in [(6, 6), (8, 8), (12, 10), (16, 12)]:
    Dx, x = cheb(Nx); Dt, t = cheb(Nt); t = (t+1)*Tm/2; Dt = Dt*2/Tm; Lm = np.kron(np.eye(Nx+1), Dt)-nu*np.kron(Dx@Dx, np.eye(Nt+1)); b = np.zeros(Lm.shape[0])
    for i in range(Nx+1):
        for j in range(Nt+1):
            k = i*(Nt+1)+j
            if i in (0, Nx): Lm[k] = 0; Lm[k, k] = 1
            elif j == Nt: Lm[k] = 0; Lm[k, k] = 1; b[k] = np.cos(np.pi*x[i]/2)
    u = np.linalg.solve(Lm, b).reshape(Nx+1, Nt+1); X, TT = np.meshgrid(x, t, indexing='ij')
    P('Nx=%d Nt=%d unknowns %d max error %.1e' % (Nx, Nt, (Nx+1)*(Nt+1), np.abs(u-np.exp(-nu*np.pi**2/4*TT)*np.cos(np.pi*X/2)).max()))
P('== eigenvalue signs of kernel matrices on 6 random points in [0,1]')
xr = np.sort(np.random.default_rng(5).random(6)); rr1 = np.abs(xr[:, None]-xr[None])
for nm, A in (('r^2', rr1**2), ('cos r', np.cos(rr1)), ('multiquadric', np.sqrt(1+rr1**2)), ('r^3', rr1**3), ('Gaussian', np.exp(-rr1**2))): P(nm, ['%.1e' % v for v in np.linalg.eigvalsh(A)])
P('== RKHS (Gaussian eps=3): norm and power-function bound')
e = 3.0; ph = lambda r: np.exp(-(e*r)**2); cc = np.array([-0.55, 0.1, 0.42]); ac = np.array([1.0, -0.7, 0.5]); fr = lambda x: (ac[None]*ph(x[:, None]-cc[None])).sum(1)
fnorm = np.sqrt(ac@ph(cc[:, None]-cc[None])@ac); xt = np.linspace(-1, 1, 801)
for N in (6, 10, 14):
    x = np.linspace(-1, 1, N); A = ph(x[:, None]-x[None]); lam = np.linalg.solve(A, fr(x)); s = ph(xt[:, None]-x[None])@lam; kk = ph(xt[:, None]-x[None])
    P2 = 1-np.einsum('ij,ij->i', kk, np.linalg.solve(A, kk.T).T); Pw = np.sqrt(np.maximum(P2, 0)); er = np.abs(fr(xt)-s)
    P('N=%d |f|_N=%.4f |s|_N=%.4f max err %.2e max P*|f| %.2e bound holds: %s (max(err-P|f|)=%.1e)' % (N, fnorm, np.sqrt(lam@A@lam), er.max(), (Pw*fnorm).max(), bool((er <= Pw*fnorm+1e-9).all()), (er-Pw*fnorm).max()))
P('== variable eps / anisotropy tests: see text numbers')
f3 = lambda x: np.exp(-60*x**2)+0.3*np.sin(3*x); xt = np.linspace(-1, 1, 1601)
def fitv(x, ev):
    A = np.exp(-(ev[None, :]*(x[:, None]-x[None]))**2)
    try: lam = np.linalg.solve(A, f3(x))
    except Exception: return 9
    return np.abs(np.exp(-(ev[None, :]*(xt[:, None]-x[None]))**2)@lam-f3(xt)).max()
for N in (21, 31, 41):
    x = np.linspace(-1, 1, N); bc = min((fitv(x, np.full(N, e)), e) for e in np.arange(1, 30, .5)); bv = min((fitv(x, e0*(1+k*np.exp(-(x/0.3)**2))), e0, k) for e0 in np.arange(1, 15, .5) for k in (0.5, 1, 2, 3))
    P('N=%d constant eps best (%.1e, eps=%.1f); variable eps best (%.1e, e0=%.1f,k=%.1f)' % (N, *bc, *bv))
g2 = lambda p: np.tanh(5*(p[:, 0]-0.5))*np.cos(p[:, 1]); gg2 = np.linspace(0, 1, 31); T2 = np.array(np.meshgrid(gg2, gg2)).reshape(2, -1).T
m = 9; Pn = np.array(np.meshgrid(np.linspace(0, 1, m), np.linspace(0, 1, m))).reshape(2, -1).T
def fit2(ex, ey):
    d = Pn[:, None]-Pn[None]; A = np.exp(-(ex*d[..., 0])**2-(ey*d[..., 1])**2)
    try: lam = np.linalg.solve(A, g2(Pn))
    except Exception: return 9
    dt = T2[:, None]-Pn[None]; return np.abs(np.exp(-(ex*dt[..., 0])**2-(ey*dt[..., 1])**2)@lam-g2(T2)).max()
P('isotropic best', min((fit2(e, e), e) for e in np.arange(1, 12, .5)), 'anisotropic best', min((fit2(ex, ey), ex, ey) for ex in np.arange(1, 16, 1) for ey in np.arange(0.5, 6, .5)))
P('== node layouts 2-D Gaussian eps=3 N=144')
from scipy.stats import qmc
f4 = lambda p: np.exp(-3*((p[..., 0]-.2)**2+(p[..., 1]+.1)**2))*np.cos(2*p[..., 0])
def i4(p, e=3.0):
    A = np.exp(-(e*nrm['2'](p[:, None]-p[None]))**2); lam = np.linalg.solve(A, f4(p)); return np.abs(np.exp(-(e*nrm['2'](T[:, None]-p[None]))**2)@lam-f4(T)).max(), np.linalg.cond(A)
for N in (64, 144):
    m = int(np.sqrt(N)); gr = np.array(np.meshgrid(np.linspace(0, 1, m), np.linspace(0, 1, m))).reshape(2, -1).T
    rn = [i4(rng.random((N, 2)))[0] for _ in range(20)]
    P('N=%d grid %.1e (cond %.0e) Halton %.1e random median %.1e max %.1e' % (N, *i4(gr)[:2], i4(qmc.Halton(2, seed=1).random(N))[0], np.median(rn), max(rn)))

# ---------- extras ----------
P('== EXTRA: 3-node example (Gaussian eps=1, nodes -1,0,1, data u=(0,1,0))')
x3 = np.array([-1., 0, 1]); A3 = np.exp(-(x3[:, None]-x3[None])**2); l3 = np.linalg.solve(A3, [0, 1, 0.]); P('A=', np.round(A3, 4).tolist(), 'lambda=', np.round(l3, 4), 'cond %.1f' % np.linalg.cond(A3))
D3, _ = dm('ga', x3, 1.0); P('D (first-derivative matrix)=', np.round(D3, 4).tolist())
dx3 = x3[:, None]-x3[None]; L2 = (4*dx3**2-2)*np.exp(-dx3**2); P('2nd-derivative matrix row for centre node:', np.round(np.linalg.solve(A3.T, L2.T).T[1], 4))
P('== EXTRA: divergence-free vs componentwise interpolation of Taylor-Green u=(sin x cos y, -cos x sin y), 2pi-box, N Halton nodes, Gaussian eps=0.9')
from scipy.stats import qmc
def tg(p): return np.stack([np.sin(p[:, 0])*np.cos(p[:, 1]), -np.cos(p[:, 0])*np.sin(p[:, 1])], 1)
ee = 0.9
def Phi(d):  # matrix kernel (Delta I - grad grad^T) phi, phi=exp(-ee^2 r^2); d: (...,2)
    X, Y = d[..., 0], d[..., 1]
    p = np.exp(-ee**2*(X**2+Y**2)); pxx = (-2*ee**2+4*ee**4*X**2)*p; pyy = (-2*ee**2+4*ee**4*Y**2)*p; pxy = 4*ee**4*X*Y*p
    return pyy, -pxy, -pxy, pxx
gT = np.linspace(0, 2*np.pi, 25); TT2 = np.array(np.meshgrid(gT, gT)).reshape(2, -1).T
for N in (36, 100, 196):
    pts = qmc.Halton(2, seed=3).random(N)*2*np.pi; d = pts[:, None]-pts[None]; a, b, c, dd_ = Phi(d)
    Mb = np.block([[a, b], [c, dd_]]); U = tg(pts); co = np.linalg.solve(Mb, np.hstack([U[:, 0], U[:, 1]]))
    dt = TT2[:, None]-pts[None]; at, bt, ct, dt_ = Phi(dt); u1 = at@co[:N]+bt@co[N:]; u2 = ct@co[:N]+dt_@co[N:]; Ue = tg(TT2)
    erdf = max(np.abs(u1-Ue[:, 0]).max(), np.abs(u2-Ue[:, 1]).max())
    # componentwise scalar Gaussian, divergence analytic
    As = np.exp(-ee**2*(d**2).sum(-1)); lam = np.linalg.solve(As, U); Ks = np.exp(-ee**2*(dt**2).sum(-1)); us = Ks@lam
    div = (-2*ee**2*(dt[..., 0]*Ks))@lam[:, 0]+(-2*ee**2*(dt[..., 1]*Ks))@lam[:, 1]
    # div of div-free interpolant by FD
    def vdf(Q):
        a_, b_, c_, d_ = Phi(Q[:, None]-pts[None]); return np.stack([a_@co[:N]+b_@co[N:], c_@co[:N]+d_@co[N:]], 1)
    hh = 1e-5; ex = np.array([hh, 0]); ey = np.array([0, hh]); divdf = (vdf(TT2+ex)[:, 0]-vdf(TT2-ex)[:, 0]+vdf(TT2+ey)[:, 1]-vdf(TT2-ey)[:, 1])/(2*hh)
    P('N=%d: div-free kernel: max vel error %.1e, max|div| %.1e | componentwise Gaussian: max vel error %.1e, max|div| %.1e (|u|max=1)' % (N, erdf, np.abs(divdf).max(), np.abs(us-Ue).max(), np.abs(div).max()))
P('== EXTRA: rotation by 45 deg of data+nodes, norms (N=100, eps=3)')
Rt = np.array([[1, -1], [1, 1]])/np.sqrt(2); m = 10; p = np.array(np.meshgrid(np.linspace(0, 1, m), np.linspace(0, 1, m))).reshape(2, -1).T
for n in nrm:
    A = np.exp(-(3*nrm[n](p[:, None]-p[None]))**2); lam = np.linalg.solve(A, fg(p)); e1 = np.abs(np.exp(-(3*nrm[n](T[:, None]-p[None]))**2)@lam-fg(T)).max()
    pr = p@Rt.T; Tr = T@Rt.T; A = np.exp(-(3*nrm[n](pr[:, None]-pr[None]))**2); lam = np.linalg.solve(A, fg(p)); e2 = np.abs(np.exp(-(3*nrm[n](Tr[:, None]-pr[None]))**2)@lam-fg(T)).max()
    P('norm %s: error original frame %.2e, rotated frame %.2e' % (n, e1, e2))
P('== EXTRA: minimal-norm property (Gaussian eps=3, N=10)')
e = 3.0; ph = lambda r: np.exp(-(e*r)**2); x = np.linspace(-1, 1, 10); A = ph(x[:, None]-x[None]); lam = np.linalg.solve(A, fr(x)); ce = np.array([-.8, .05, .7]); X2 = np.hstack([x, ce])
A2 = ph(x[:, None]-X2[None]); G2 = ph(X2[:, None]-X2[None]); null = np.linalg.svd(A2)[2][10:]; l0 = np.hstack([lam, np.zeros(3)]); P('interpolant s norm %.5f' % np.sqrt(lam@A@lam))
for t in range(3):
    l2 = l0+null.T@(rng.standard_normal(3)*0.5); P('  other interpolant through same data: norm %.5f, node mismatch %.1e' % (np.sqrt(l2@G2@l2), np.abs(A2@l2-fr(x)).max()))
