"""RBF interpolation numerics for rbf2: shape parameter, ill-conditioning, flat limit, stagnation, spectral vs algebraic rate."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, mpmath as mp, figstyle as fs, matplotlib.pyplot as plt
mp.mp.dps = 90
f = lambda x: 1/(1+x**2)
fmp = lambda x: 1/(1+x**2)
def gauss_mp(N, eps, nt=401):
    xs = [mp.mpf(-1)+mp.mpf(2)*i/(N-1) for i in range(N)]
    A = mp.matrix(N, N)
    for i in range(N):
        for j in range(N): A[i, j] = mp.e**(-(eps*(xs[i]-xs[j]))**2)
    lam = mp.lu_solve(A, mp.matrix([fmp(x) for x in xs]))
    xt = [mp.mpf(-1)+mp.mpf(2)*i/(nt-1) for i in range(nt)]
    err = max(abs(sum(lam[j]*mp.e**(-(eps*(x-xs[j]))**2) for j in range(N))-fmp(x)) for x in xt[::4])
    s = mp.svd_r(A, compute_uv=False)
    return float(err), float(s[0]/s[N-1])
N = 15; eps_l = np.logspace(-1.3, 1.3, 14); E = []; K = []
for e in eps_l:
    er, c = gauss_mp(N, mp.mpf(e)); E.append(er); K.append(c)
E = np.array(E); K = np.array(K)
# double precision for the same
def solve_safe(A, b):
    try: return np.linalg.solve(A, b)
    except np.linalg.LinAlgError: return np.linalg.lstsq(A, b, rcond=1e-300)[0]
def gauss_dp(N, eps, nt=401, ffun=f):
    xs = np.linspace(-1, 1, N); A = np.exp(-(eps*(xs[:, None]-xs[None]))**2); lam = solve_safe(A, ffun(xs))
    xt = np.linspace(-1, 1, nt); return np.abs(np.exp(-(eps*(xt[:, None]-xs[None]))**2)@lam-ffun(xt)).max(), np.linalg.cond(A)
Ed = np.array([gauss_dp(N, e)[0] for e in eps_l]); Kd = np.array([gauss_dp(N, e)[1] for e in eps_l])
xs = np.linspace(-1, 1, N); xt = np.linspace(-1, 1, 801)
P = np.polynomial.polynomial; c = np.polyfit(xs, f(xs), N-1) if False else None
from numpy.polynomial import chebyshev
# polynomial interpolation on same equispaced points (barycentric, stable)
from scipy.interpolate import BarycentricInterpolator
pe = np.abs(BarycentricInterpolator(xs, f(xs))(xt)-f(xt)).max()
print("flat-limit (poly interpolation, 15 equispaced pts) error:", pe)
for e, a, b, cc, d in zip(eps_l, E, Ed, K, Kd): print(f"eps={e:.3f} err_mp={a:.2e} err_dp={b:.2e} cond_mp={cc:.1e} cond_dp={d:.1e}")
# (a) basis functions
fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.3))
r = np.linspace(-3, 3, 400)
for e, ls in zip([1, 3, 6], fs.LS):  ax[0].plot(r, np.exp(-(e*r)**2), ls=ls, label=rf'$\varepsilon={e}$')
ax[0].set_xlabel('$x-x_j$'); ax[0].set_ylabel(r'$\phi(r)$'); ax[0].legend()
ax[1].loglog(eps_l, E, 'k-', marker='o', ms=3, label='error, 90 digits'); ax[1].loglog(eps_l, Ed, 'r--', marker='s', ms=3, label='error, double')
ax[1].axhline(pe, color='b', ls=':', label='polynomial interpolation'); ax[1].set_xlabel(r'shape parameter $\varepsilon$'); ax[1].set_ylabel(r'max interpolation error'); ax[1].set_ylim(1e-6, 1e3); ax[1].legend(loc='upper center', fontsize=8)
ax[2].loglog(eps_l, K, 'k-', marker='o', ms=3, label='cond $A$, 90 digits'); ax[2].axhline(1/2.2e-16, color='r', ls='--', label=r'$1/u$ ($u=2.2\times10^{-16}$)'); ax[2].set_xlabel(r'shape parameter $\varepsilon$'); ax[2].set_ylabel('condition number of $A$'); ax[2].legend(loc='lower left', fontsize=8); fig.subplots_adjust(wspace=0.38)
for a, t in zip(ax, 'abc'): a.text(0.03, 0.92, f'({t})', transform=a.transAxes)
fs.save(fig, 'ch32_rbf2_shape', params=dict(N=N, f='1/(1+x^2)', digits=90))
# convergence: fixed eps spectral (mp), stationary eps=c/h (dp), PHS r^3,r^5 algebraic (dp)
Ns = [5, 7, 9, 11, 13, 15, 17, 19, 21, 25, 29]; Efix = [gauss_mp(n, mp.mpf(2))[0] for n in Ns]
Estat = []; Estat4 = []; Ns2 = [9, 17, 33, 65, 129]
g = lambda x: np.exp(np.sin(2*x))*np.cos(x) 
for n in Ns2:
    xs = np.linspace(-1, 1, n); h = 2/(n-1); e = 0.8/h**0  # constant eps relative to h: eps*h = 0.8*... set eps=1/h*0.8*h? use eps h = 0.8
    for ls_, c_ in ((Estat, 0.8), (Estat4, 0.4)):
        e = c_/h; A = np.exp(-(e*(xs[:, None]-xs[None]))**2); lam = solve_safe(A, g(xs)); xt = np.linspace(-1, 1, 2001)
        ls_.append(np.abs(np.exp(-(e*(xt[:, None]-xs[None]))**2)@lam-g(xt)).max())
        if c_ == 0.4: print('cond stationary 0.4', n, np.linalg.cond(A))
print("stationary 0.8:", Estat, "0.4:", Estat4)
def phs(n, m, poly=True, ff=g):
    xs = np.linspace(-1, 1, n); R = np.abs(xs[:, None]-xs[None]); A = R**m; q = {1: 0, 3: 1, 5: 2, 7: 5}[m] if poly else 0
    if poly:
        deg = q; Pm = np.vander(xs, deg+1, increasing=True); M = np.block([[A, Pm], [Pm.T, np.zeros((deg+1, deg+1))]]); rhs = np.r_[ff(xs), np.zeros(deg+1)]
    else: M = A; rhs = ff(xs)
    c = np.linalg.solve(M, rhs); xt = np.linspace(-1, 1, 2001); Rt = np.abs(xt[:, None]-xs[None])**m; s = Rt@c[:n]
    if poly: s = s+np.vander(xt, deg+1, increasing=True)@c[n:]
    return np.abs(s-ff(xt)).max()
Nph = [9, 17, 33, 65, 129]
Ph = {m: [phs(n, m) for n in Nph] for m in (1, 3, 5, 7)}
for m, v in Ph.items(): print("PHS r^%d with poly" % m, ["%.2e" % x for x in v], "rates", np.round(np.diff(np.log2(v))*-1, 2))
print("stationary rates", np.round(-np.diff(np.log2(Estat)), 2))
sl = np.polyfit(Ns, np.log(Efix), 1); print("Gaussian eps=2 fixed: ln E = %.3f N + %.3f" % tuple(sl), Efix)
fig, ax = plt.subplots(1, 2, figsize=(8, 3.2))
ax[0].semilogy(Ns, Efix, 'k-o', ms=3, label=r'Gaussian, $\varepsilon=2$ fixed'); ax[0].semilogy(Ns, np.exp(np.polyval(sl, Ns)), 'r--', label=rf'fit $\propto e^{{{sl[0]:.2f}N}}$')
ax[0].set_xlabel('number of nodes $N$'); ax[0].set_ylabel('max error'); ax[0].legend()
ax[1].loglog(Nph, Ph[3], 'k-o', ms=3, label=r'PHS $r^3$'); ax[1].loglog(Nph, Ph[5], 'r--s', ms=3, label=r'PHS $r^5$'); ax[1].loglog(Nph, Ph[7], 'b-.^', ms=3, label=r'PHS $r^7$')
ax[1].loglog(Ns2, Estat, 'c:', marker='d', ms=3, label=r'Gaussian, $\varepsilon h=0.8$ fixed'); ax[1].loglog(Ns2, Estat4, 'm-.', marker='v', ms=3, label=r'Gaussian, $\varepsilon h=0.4$ fixed')
ax[1].set_xlabel('number of nodes $N$'); ax[1].set_ylabel('max error'); ax[1].legend(fontsize=8, loc='lower left')
for a, t in zip(ax, 'ab'): a.text(0.03, 0.92, f'({t})', transform=a.transAxes)
fs.save(fig, 'ch32_rbf2_rates', params=dict(f='exp(sin 2x)cos x', Ns=Ns))
# PHS with/without polynomial (m=3), and CPD facts
nop = [phs(n, 3, poly=False) for n in Nph]; print("r^3 no poly:", ["%.2e" % x for x in nop], " with:", ["%.2e" % x for x in Ph[3]])
xs = np.linspace(-1, 1, 9); R = np.abs(xs[:, None]-xs[None])
for m in (3,): 
    A = R**m; ev = np.linalg.eigvalsh(A); print("r^3 matrix eigenvalues signs (+,-):", (ev > 0).sum(), (ev < 0).sum())
    Pm = np.vander(xs, 2, increasing=True); Q = np.linalg.qr(Pm, mode='complete')[0][:, 2:]; ev2 = np.linalg.eigvalsh(Q.T@A@Q); print("  on subspace orthogonal to polys deg<2: min eig", ev2.min(), ev2.max())
# 1D three-point example for appended polynomial
x3 = np.array([0., 1., 3.]); A = np.abs(x3[:, None]-x3[None])**3; Pm = np.vander(x3, 2, increasing=True)
M = np.block([[A, Pm], [Pm.T, np.zeros((2, 2))]]); y = np.array([1., 3., 2.]); c = np.linalg.solve(M, np.r_[y, 0, 0]); print("3pt example A=", A.tolist(), "c=", c)
# IMQ as Gaussian mixture
r = np.linspace(0, 3, 7); from scipy.integrate import quad
print("IMQ mixture check:", max(abs(1/np.sqrt(1+rr**2)-quad(lambda t: t**-0.5*np.exp(-t)*np.exp(-t*rr**2), 0, np.inf)[0]/np.sqrt(np.pi)) for rr in r))
