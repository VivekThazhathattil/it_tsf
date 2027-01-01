"""ch32 reduced-order / UQ / information figures: POD, DMD, non-normal growth, polynomial chaos, mutual information."""
import numpy as np, figstyle as fs
from figstyle import plt
from scipy.linalg import expm
from math import factorial
rng = np.random.default_rng(11)
# ---------- tiny POD example ----------
X = np.array([[2., 1, -2, -1], [1, 2, -1, -2], [0.2, 0.1, -0.1, -0.2]])
Um, s, Vt = np.linalg.svd(X, full_matrices=False)
print('tiny POD s', s, '\nU', Um, '\nVt', Vt, '\nenergy', s**2/np.sum(s**2))
Cm = X.T@X; print('snapshot eig', np.linalg.eigvalsh(Cm)[::-1])
# ---------- POD of synthetic shear-layer-like field ----------
nx, nt = 128, 240; x = np.linspace(0, 2*np.pi, nx, endpoint=False); t = np.arange(nt)*0.1
g1 = np.exp(-((x - np.pi)/1.2)**2); g2 = np.exp(-((x - np.pi)/0.8)**2)
Xs = (np.sin(x[:, None] - 2.0*t[None, :])*g1[:, None] + 0.5*np.sin(2*x[:, None] - 3.3*t[None, :] + 0.7)*g2[:, None]
      + 0.15*np.sin(3*x[:, None] - 1.1*t[None, :])*g1[:, None] + 0.02*rng.standard_normal((nx, nt)))
Xs = Xs - Xs.mean(1, keepdims=True)
Cs = Xs.T@Xs/nt; lam, V = np.linalg.eigh(Cs); idx = np.argsort(lam)[::-1]; lam, V = lam[idx], V[:, idx]
Phi = Xs@V[:, :6]/np.sqrt(lam[:6]*nt); a = Phi.T@Xs
en = lam/lam.sum(); print('POD energy first 8', np.round(en[:8], 4), 'cum6', en[:6].sum())
fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.9))
ax[0].semilogy(np.arange(1, 21), en[:20], 'ko-', ms=3); ax[0].set_xlabel('mode index $n$'); ax[0].set_ylabel(r'energy fraction $\lambda_n/\sum\lambda$')
for i, (st, c) in enumerate(zip(['-', '--', '-.'], 'krb')): ax[1].plot(x, Phi[:, i], c=c, ls=st, label=f'$\\phi_{i+1}$')
ax[1].set_xlabel('$x$'); ax[1].set_ylabel(r'spatial mode $\phi_n(x)$'); ax[1].legend(fontsize=7)
ax[2].plot(a[0], a[1], 'k-', lw=0.6); ax[2].set_xlabel(r'$a_1(t)$'); ax[2].set_ylabel(r'$a_2(t)$'); ax[2].set_aspect('equal', 'datalim')
fs.save(fig, 'ch32_pod', params=dict(nx=nx, nt=nt, noise=0.02))
# ---------- DMD eigenvalues ----------
dt = 0.01; modes = [(1.0, 0.0), (2.5, -0.8), (4.2, 0.3)]; m = 40; nt = 400
tt = np.arange(nt)*dt; Q = rng.standard_normal((m, 6)); Z = np.zeros((6, nt))
for j, (f_, sg) in enumerate(modes):
    om = 2*np.pi*f_; Z[2*j] = np.exp(sg*tt)*np.cos(om*tt + j); Z[2*j+1] = np.exp(sg*tt)*np.sin(om*tt + j)
Xd = Q@Z
def dmd(Xd, r):
    X1, X2 = Xd[:, :-1], Xd[:, 1:]; U, S, Vh = np.linalg.svd(X1, full_matrices=False); U, S, Vh = U[:, :r], S[:r], Vh[:r]
    At = U.conj().T@X2@Vh.conj().T/S; return np.linalg.eigvals(At)
ex = np.array([np.exp((sg + s_*1j*2*np.pi*f_)*dt) for f_, sg in modes for s_ in (1, -1)])
Xn = Xd + 0.05*np.std(Xd)*rng.standard_normal(Xd.shape)
l0 = dmd(Xd, 6); l1 = dmd(Xn, 6); l2 = dmd(Xn, 20)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3)); th = np.linspace(0, 2*np.pi, 300)
ax[0].plot(np.cos(th), np.sin(th), 'k-', lw=0.6); ax[0].plot(ex.real, ex.imag, 'k+', ms=10, label='true'); ax[0].plot(l0.real, l0.imag, 'ro', mfc='none', label='DMD, clean data')
ax[0].plot(l1.real, l1.imag, 'bs', mfc='none', ms=5, label='DMD, 5% noise, $r=6$'); ax[0].plot(l2.real, l2.imag, 'm.', ms=3, label='noisy, $r=20$')
ax[0].set_xlabel(r'Re$(\lambda)$'); ax[0].set_ylabel(r'Im$(\lambda)$'); ax[0].set_aspect('equal'); ax[0].legend(fontsize=6, loc='lower left')
ax[1].set_xlim(0.9, 1.01); ax[0].set_xlim(-1.1, 1.1); ax[0].set_ylim(-1.1, 1.1)
ax[1].plot(np.cos(th), np.sin(th), 'k-', lw=0.6); ax[1].plot(ex.real, ex.imag, 'k+', ms=10); ax[1].plot(l0.real, l0.imag, 'ro', mfc='none'); ax[1].plot(l1.real, l1.imag, 'bs', mfc='none', ms=5)
ax[1].set_ylim(-0.05, 0.4); ax[1].set_xlim(0.95, 1.003); ax[1].set_xlabel(r'Re$(\lambda)$'); ax[1].set_ylabel(r'Im$(\lambda)$')
fs.save(fig, 'ch32_dmd', params=dict(dt=dt, modes=modes, noise=0.05))
def cont(l): return np.log(l)/dt
print('true cont', np.round(np.log(ex)/dt, 3)); print('clean', np.round(np.sort_complex(cont(l0)), 3)); print('noisy r6', np.round(np.sort_complex(cont(l1)), 3))
# ---------- non-normal growth ----------
a_, b_, sh = 0.02, 0.03, 1.0; A = np.array([[-a_, 0], [-sh, -b_]])
ts = np.linspace(0, 300, 600); G = np.array([np.linalg.norm(expm(A*tt_), 2)**2 for tt_ in ts]); print('max G', G.max(), 'at t', ts[G.argmax()])
G2 = np.array([max(np.exp(-2*a_*tt_), np.exp(-2*b_*tt_)) for tt_ in ts])
om = np.linspace(-0.2, 0.2, 400); Rn = np.array([np.linalg.norm(np.linalg.inv(1j*w*np.eye(2) - A), 2) for w in om]); Rn_eig = np.array([1/min(abs(1j*w + a_), abs(1j*w + b_)) for w in om])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(ts, G, 'k-', label=r'$\|e^{At}\|^2$ (non-normal)'); ax[0].plot(ts, G2, 'r--', label='eigenvalue decay alone'); ax[0].set_xlabel('$t$'); ax[0].set_ylabel('energy amplification $G(t)$'); ax[0].legend(fontsize=7)
ax[1].semilogy(om, Rn, 'k-', label=r'$\|(i\omega I-A)^{-1}\|$'); ax[1].semilogy(om, Rn_eig, 'r--', label='$1/$distance to eigenvalue'); ax[1].set_xlabel(r'$\omega$'); ax[1].set_ylabel('resolvent norm'); ax[1].legend(fontsize=7)
fs.save(fig, 'ch32_resolvent', params=dict(a=a_, b=b_, shear=sh))
print('resolvent norm at 0:', Rn[200], Rn_eig[200])
# ---------- polynomial chaos ----------
sg = 0.5; N = 7; c = np.array([sg**n/factorial(n)*np.exp(sg**2/2) for n in range(N)]); varn = np.array([factorial(n)*c[n]**2 if n else 0.0 for n in range(N)])
mean_ex = np.exp(sg**2/2); var_ex = np.exp(sg**2)*(np.exp(sg**2) - 1); print('pce', c, 'mean', mean_ex, 'var', var_ex, 'cum var frac', np.cumsum(varn)/var_ex)
xi = rng.standard_normal(200000); from numpy.polynomial.hermite_e import hermeval
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].semilogy(range(1, N), 1 - np.cumsum(varn)[1:]/var_ex + 1e-16, 'ko-', ms=4); ax[0].set_xlabel('chaos order $P$'); ax[0].set_ylabel('relative variance error')
yy = np.linspace(0.05, 4, 400); pdf = np.exp(-(np.log(yy)**2)/(2*sg**2))/(yy*sg*np.sqrt(2*np.pi))
ax[1].plot(yy, pdf, 'k-', label='exact (lognormal)')
for P, cl, ls in [(1, 'r', '--'), (3, 'b', '-.')]:
    yp = hermeval(xi, c[:P+1]*1.0); h, e = np.histogram(yp, bins=120, range=(0, 4), density=True); ax[1].plot(0.5*(e[1:] + e[:-1]), h, c=cl, ls=ls, label=f'chaos $P={P}$')
ax[1].set_xlabel('$Y$'); ax[1].set_ylabel('PDF'); ax[1].legend(fontsize=7)
fs.save(fig, 'ch32_pce', params=dict(sigma=sg, N=N))
# ---------- information content of a probe signal ----------
TIs = 1.0; tau = np.linspace(0.01, 5, 200); rho = np.exp(-tau/TIs); MI = -0.5*np.log2(1 - rho**2)
fsT = np.logspace(0, 2, 100); rr = np.exp(-1/fsT); D = 0.01
bps = np.maximum(0.5*np.log2(2*np.pi*np.e*(1 - rr**2)/D**2), 0); r0 = 0.5*np.log2(2*np.pi*np.e/D**2)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(tau, MI, 'k-'); ax[0].set_xlabel(r'lag $\tau/T_I$'); ax[0].set_ylabel(r'$I(u(t);u(t+\tau))$ (bits)'); ax[0].set_yscale('log')
ax[1].plot(fsT, np.full_like(fsT, r0), 'k--', label='marginal entropy $H(u_n)$'); ax[1].semilogx(fsT, bps, 'r-', label=r'$H(u_n|u_{n-1})$ (new information)')
ax[1].set_xlabel(r'sampling rate $f_sT_I$'); ax[1].set_ylabel('bits per sample'); ax[1].legend(fontsize=7)
fs.save(fig, 'ch32_info', params=dict(delta_over_sigma=D))
print('H marginal', r0, 'MI at tau=0.1,1,3:', [round(-0.5*np.log2(1 - np.exp(-2*t_)), 3) for t_ in (0.1, 1, 3)])
for f_ in (1, 10, 100): rr_ = np.exp(-1/f_); print('fsTI', f_, 'bits/sample', 0.5*np.log2(2*np.pi*np.e*(1 - rr_**2)/D**2))
