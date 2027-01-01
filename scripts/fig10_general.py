from figstyle import *
from scipy.optimize import brentq
rng = np.random.default_rng(10)
# ---- Moody-type chart
def colebrook(Re, e):
    g = lambda f: 1/np.sqrt(f) + 2*np.log10(e/3.7 + 2.51/(Re*np.sqrt(f)))
    return brentq(g, 1e-4, 1.0)
fig, ax = plt.subplots(figsize=(5.6, 3.5))
Rl = np.logspace(2.5, np.log10(2300), 20); ax.loglog(Rl, 64/Rl, 'r-', label=r'laminar $64/\Re$')
Rt = np.logspace(np.log10(4000), 8, 60)
for e, ls, c in [(0, '-', 'k'), (1e-4, '--', 'b'), (1e-3, '-.', 'c'), (1e-2, ':', 'm')]:
    ax.loglog(Rt, [colebrook(R, e) for R in Rt], ls=ls, color=c, label=r'Colebrook, $k_s/D=%g$' % e if e else 'Colebrook, smooth')
Rb = np.logspace(np.log10(4000), 5, 20); ax.loglog(Rb, 0.3164*Rb**-0.25, 'g', ls=(0, (5, 1, 1, 1, 1, 1)), label=r'Blasius $0.316\,\Re^{-1/4}$')
ax.axvspan(2300, 4000, color='0.88'); ax.text(3050, 0.12, 'critical', rotation=90, ha='center', va='center', fontsize=8)
ax.set_xlim(3e2, 1e8); ax.set_ylim(0.005, 0.2)
ax.set_xlabel(r'$\Re_D=U_bD/\nu$'); ax.set_ylabel(r'Darcy friction factor $f$'); ax.legend(fontsize=7.5, loc='lower left')
print('f_lam(1e5)=%.2e, f_turb(1e5)=%.4f ratio=%.1f' % (64/1e5, colebrook(1e5, 0), colebrook(1e5, 0)/(64/1e5)))
save(fig, 'ch10_moody', params=dict(model='Colebrook-White, Blasius, Hagen-Poiseuille'))
# ---- Reynolds decomposition and ergodicity
tau, dt, T = 1.0, 0.05, 400.0; n = int(T/dt); N = 300; a = np.exp(-dt/tau)
x = np.empty((N, n)); x[:, 0] = rng.standard_normal(N)
for i in range(1, n): x[:, i] = a*x[:, i-1] + np.sqrt(1-a*a)*rng.standard_normal(N)
t = np.arange(n)*dt; Um = 5.0
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.0))
a1.plot(t[:600], Um + x[0, :600], 'k', lw=0.8, label=r'$u(t)=U+u^\prime(t)$'); a1.axhline(Um, color='r', ls='--', label=r'$U$')
a1.set_xlim(0, 30); a1.set_ylim(2, 8); a1.set_xlabel(r'$t/T_I$'); a1.set_ylabel(r'$u$ (m s$^{-1}$)'); a1.legend(loc='upper right', fontsize=8)
cs = np.cumsum(x, axis=1)/np.arange(1, n+1); Ts = np.logspace(0, np.log10(T), 30); idx = (Ts/dt).astype(int)-1
a2.loglog(Ts, cs[:, idx].std(axis=0), 'ko', ms=3.5, label=r'$N=300$ realisations')
th = np.sqrt(2*tau/Ts*(1-tau/Ts*(1-np.exp(-Ts/tau)))); a2.loglog(Ts, th, 'r-', label='exact, OU process')
a2.loglog(Ts[12:], np.sqrt(2*tau/Ts[12:]), 'b--', label=r'$\sqrt{2T_I/T}$')
a2.set_xlabel(r'averaging time $T/T_I$'); a2.set_ylabel(r'rms error of $\langle u\rangle_T/u_{rms}$'); a2.legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch10_ergodic', params=dict(model='Ornstein-Uhlenbeck surrogate signal', N=N, TI=tau, dt=dt))
# ---- pipe profiles
fig, ax = plt.subplots(figsize=(4.6, 3.3)); r = np.linspace(-1, 1, 801); s = 1-np.abs(r)
ax.plot(1-r**2, r, 'r-', label=r'laminar $1-(r/R)^2$')
for nn, ls, c in [(7, '--', 'k'), (10, '-.', 'b')]: ax.plot(s**(1/nn), r, ls=ls, color=c, label=r'power law $n=%d$' % nn)
ax.set_xlim(0, 1.75); ax.set_ylim(-1, 1); ax.set_xlabel(r'$u/U_{max}$'); ax.set_ylabel(r'$r/R$'); ax.legend(loc='center right', fontsize=8)
for nn in (7, 10): print('n=%d Ub/Umax=%.4f' % (nn, 2*nn**2/((nn+1)*(2*nn+1))))
save(fig, 'ch10_pipe', params=dict(n=[7, 10]))
# ---- (u',v') scatter
sg = np.array([1.0, 0.5]); rho = -0.45; C = np.array([[1, rho*1*0.5*2], [rho*0.5*2, 1]])
cov = np.array([[sg[0]**2, rho*sg[0]*sg[1]], [rho*sg[0]*sg[1], sg[1]**2]]); z = rng.multivariate_normal([0, 0], cov, 1500)
fig, ax = plt.subplots(figsize=(4.6, 3.6)); ax.plot(z[:, 0], z[:, 1], 'k.', ms=2, alpha=0.5)
w, V = np.linalg.eigh(cov); ph = np.linspace(0, 2*np.pi, 200)
for k, ls in [(1, '-'), (2, '--')]:
    e = V @ (k*np.sqrt(w)[:, None]*np.array([np.cos(ph), np.sin(ph)])); ax.plot(e[0], e[1], 'r', ls=ls)
ax.axhline(0, color='0.5', lw=0.6); ax.axvline(0, color='0.5', lw=0.6); ax.set_aspect('equal'); ax.set_xlim(-3.5, 3.5); ax.set_ylim(-2.0, 2.0)
for xx, yy, tx in [(2.4, 1.6, 'Q1'), (-2.6, 1.6, 'Q2 ejection'), (-2.6, -1.8, 'Q3'), (1.5, -1.8, 'Q4 sweep')]: ax.text(xx, yy, tx, fontsize=8, ha='center')
ax.set_xlabel(r"$u^\prime/u_{rms}$"); ax.set_ylabel(r"$v^\prime/u_{rms}$"); print('<u v> =', np.mean(z[:, 0]*z[:, 1]), 'target', cov[0, 1])
save(fig, 'ch10_uvscatter', params=dict(rho=rho, sig_u=1, sig_v=0.5, N=1500, note='synthetic Gaussian sample'))
# ---- Kolmogorov strain-rate scaling
nu, eps, L = 1.5e-5, 1.0, 1.0; eta = (nu**3/eps)**0.25; ue = (nu*eps)**0.25; te = (nu/eps)**0.5
l = np.logspace(-1.0, np.log10(L/eta), 300)*eta/eta; ln = np.logspace(-2, np.log10(L/eta), 400)
u = np.where(ln > 1, ln**(1/3), ln); S = np.where(ln > 1, ln**(-2/3), 1.0); dis = S**2
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.loglog(ln, u, 'k-', label=r'$u(\ell)/u_\eta$'); ax.loglog(ln, S, 'r--', label=r'$S(\ell)\,\tau_\eta=\ell^{-2/3}$')
ax.loglog(ln, dis, 'b-.', label=r'$\nu S^2(\ell)/\varepsilon$')
ax.axvline(1, color='0.6', lw=0.7); ax.set_xlabel(r'$\ell/\eta$'); ax.set_ylabel('normalised by Kolmogorov scales'); ax.legend(fontsize=8)
ax.set_xlim(1e-2, L/eta); print('eta=%.3e m, Leta=%.0f' % (eta, L/eta))
save(fig, 'ch10_strain', params=dict(nu=nu, eps=eps, L=L, eta=eta))
