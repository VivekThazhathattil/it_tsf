import numpy as np, figstyle as fs
from figstyle import plt, LS
def sv(fig, *a, **k):
    fig.tight_layout(); return fs.save(fig, *a, **k)
from scipy.linalg import eig
rng = np.random.default_rng(1)
# A: OU sampling error of the mean
dt, TI, Np, Nt = 0.05, 1.0, 600, 16000
a = np.exp(-dt/TI); s = np.sqrt(1-a*a)
u = np.empty((Np, Nt)); u[:, 0] = rng.standard_normal(Np)
for i in range(1, Nt): u[:, i] = a*u[:, i-1] + s*rng.standard_normal(Np)
cm = np.cumsum(u, axis=1)/np.arange(1, Nt+1); T = np.arange(1, Nt+1)*dt
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
t = np.arange(Nt)*dt; m = t < 40
ax[0].plot(t[m], u[0, m], 'k-', lw=0.8, label=r"$u'(t)/u_{rms}$"); ax[0].plot(t[m], cm[0, m], 'r--', label='running mean')
ax[0].set_xlabel(r'$t/T_I$'); ax[0].set_ylabel('normalised signal'); ax[0].legend(loc='lower right')
idx = np.unique(np.geomspace(20, Nt-1, 40).astype(int))
ax[1].loglog(T[idx]/TI, cm[:, idx].std(axis=0), 'ko', ms=4, label='simulation (600 records)')
ax[1].loglog(T[idx]/TI, np.sqrt(2*TI/T[idx]), 'r--', label=r'$\sqrt{2T_I/T}$')
ax[1].set_xlabel(r'$T/T_I$'); ax[1].set_ylabel(r'rms error of mean$/u_{rms}$'); ax[1].legend()
sv(fig, 'ch10_more_sampling', params=dict(dt=dt, TI=TI, Np=Np, Nt=Nt))
for T0 in (100, 500): j = int(T0/dt)-1; print('T/TI', T0, cm[:, j].std(), np.sqrt(2/T0))
# B: scales vs Re
ReL = np.geomspace(1e2, 1e8, 200); lam = np.sqrt(15)*ReL**-.5; eta = ReL**-.75
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].loglog(ReL, lam, 'k-', label=r'$\lambda/L$'); ax[0].loglog(ReL, eta, 'r--', label=r'$\eta/L$')
ax[0].set_xlabel(r'$\mathrm{Re}_L=u'+"'"+r'L/\nu$'); ax[0].set_ylabel('length / $L$'); ax[0].legend()
ax[1].loglog(ReL, np.sqrt(15*ReL), 'k-', label=r'$\mathrm{Re}_\lambda=\sqrt{15\,\mathrm{Re}_L}$'); ax[1].loglog(ReL, ReL**.75, 'r--', label=r'$L/\eta$'); ax[1].loglog(ReL, ReL**.25/np.sqrt(15)*ReL**.25*0+ (lam/eta), 'b-.', label=r'$\lambda/\eta$')
ax[1].set_xlabel(r'$\mathrm{Re}_L$'); ax[1].set_ylabel('ratio'); ax[1].legend()
sv(fig, 'ch10_more_relambda', params=dict(model='eps=u^3/L, lam=sqrt(15 nu u^2/eps)'))
for R in (1e4, 1e5, 1e6): print('ReL', R, 'Rel', np.sqrt(15*R), 'L/eta', R**.75, 'lam/L', np.sqrt(15/R))
# C: Rayleigh tanh
N = 400; Lh = 14.; y = np.linspace(-Lh, Lh, N); h = y[1]-y[0]
D2 = (np.diag(np.ones(N-1), 1)-2*np.eye(N)+np.diag(np.ones(N-1), -1))/h**2
U = np.tanh(y); Upp = -2*np.tanh(y)/np.cosh(y)**2
als = np.linspace(0.02, 1.0, 50); wi = []
for al in als:
    Lp = (D2-al**2*np.eye(N))[1:-1, 1:-1]; A = (np.diag(U)@(D2-al**2*np.eye(N))-np.diag(Upp))[1:-1, 1:-1]
    w = eig(A, Lp, right=False); w = w[np.isfinite(w)]; wi.append(al*w.imag.max())
wi = np.array(wi); j = wi.argmax(); print('max growth', wi[j], 'alpha', als[j])
al = 0.4446; Lp = (D2-al**2*np.eye(N))[1:-1, 1:-1]; A = (np.diag(U)@(D2-al**2*np.eye(N))-np.diag(Upp))[1:-1, 1:-1]
w, v = eig(A, Lp); ok = np.isfinite(w); w, v = w[ok], v[:, ok]; k = w.imag.argmax(); print('c', w[k], 'wi', al*w[k].imag)
phi = v[:, k]; phi = phi/np.abs(phi).max(); ph = np.concatenate([[0], phi, [0]])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(als, wi, 'k-'); ax[0].plot(1, 0, 'ro'); ax[0].set_xlabel(r'$\alpha h$'); ax[0].set_ylabel(r'$\omega_ih/\Delta$')
ax[0].set_ylabel(r'growth rate $\omega_i\,h/(\Delta U/2)$')
ax[1].plot(y, np.abs(ph), 'k-', label=r'$|\hat\psi|$ (stream function)'); ax[1].plot(y, U/ 1., 'r--', label=r'$U/(\Delta U/2)$'); ax[1].set_xlim(-8, 8)
ax[1].set_xlabel('$y/h$'); ax[1].set_ylabel('amplitude'); ax[1].legend(loc='lower right')
sv(fig, 'ch10_more_kh', params=dict(N=N, L=Lh))
# D local Re
x = np.geomspace(1, 1e3, 50); fl = {'mixing layer': (0, 1), 'plane jet': (-.5, 1), 'round jet': (-1, 1), 'plane wake': (-.5, .5), 'round wake': (-2/3, 1/3)}
fig, ax = plt.subplots(figsize=(5.2, 3.3))
for (nm, (n, m)), c, l in zip(fl.items(), 'krbcm', LS): ax.loglog(x, x**(n+m), color=c, ls=l, label=nm+r' ($x^{%.2g}$)' % (n+m))
ax.set_xlabel(r'$x/x_0$'); ax.set_ylabel(r'$\mathrm{Re}_\delta(x)/\mathrm{Re}_\delta(x_0)$'); ax.legend(fontsize=8)
sv(fig, 'ch10_more_localre', params=fl)
# E widths
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
xi = np.linspace(0, 2.2, 400); g = np.exp(-xi**2); rh = np.sqrt(np.log(2)); r01 = np.sqrt(np.log(10))
ax[0].plot(xi, g, 'k-'); 
for xv, yv, c, l in [(1, np.exp(-1), 'r', r'$r_e$'), (rh, .5, 'b', r'$r_{1/2}$'), (r01, .1, 'g', r'$r_{0.1}$')]:
    ax[0].plot([xv, xv], [0, yv], c+'--'); ax[0].plot(xv, yv, c+'o'); ax[0].text(xv+.03, yv+.04, l, color=c)
ax[0].set_xlabel(r'$r/r_e$'); ax[0].set_ylabel(r'$U/U_c$')
yy = np.linspace(-2, 2, 400); f = .5*(1+np.tanh(2*yy)); ax[1].plot(yy, f, 'k-')  # y in units of delta_omega
ax[1].plot(yy, 2*(1+np.tanh(2*yy))*0+1/(1)*0, alpha=0)
ax[1].plot([-.25, .25], [0.5-.5*1*.25*2*0.5*2, 0.5+.5*.25*2*0.5*2]*1, 'r--') if False else None
ax[1].plot([-.5, .5], [0, 1], 'r--', label=r'slope $=1/\delta_\omega$ at centre'); 
y10, y90 = np.arctanh(-.8)/2, np.arctanh(.8)/2; ax[1].plot([y10, y90], [.1, .9], 'bo'); ax[1].annotate('', (y90, .05), (y10, .05), arrowprops=dict(arrowstyle='<->', color='b')); ax[1].text(0, 0.1, r'$\delta_{10-90}$', color='b', ha='center')
ax[1].set_ylim(-.05, 1.05); ax[1].set_xlabel(r'$y/\delta_\omega$'); ax[1].set_ylabel(r'$(U-U_1)/\Delta U$'); ax[1].legend(loc='upper left', fontsize=8)
sv(fig, 'ch10_more_widths')
print('widths: rhalf/re', rh, 'r0.1/re', r01, 'd1090/domega', y90-y10)
# F quadrant
rho = -0.45; Ns = 2_000_000; z1 = rng.standard_normal(Ns); z2 = rng.standard_normal(Ns); uu = z1; vv = rho*z1+np.sqrt(1-rho**2)*z2
Hs = np.linspace(0, 4, 41); Q = {q: [] for q in (1, 2, 3, 4)}
for H in Hs:
    big = np.abs(uu*vv) >= H*uu.std()*vv.std()
    for q, mk in {1: (uu > 0) & (vv > 0), 2: (uu < 0) & (vv > 0), 3: (uu < 0) & (vv < 0), 4: (uu > 0) & (vv < 0)}.items(): Q[q].append(np.sum(uu*vv*(mk & big))/Ns)
tot = np.mean(uu*vv); print('total', tot)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
sm = slice(0, 4000); qq = np.where(uu[sm] > 0, np.where(vv[sm] > 0, 0, 3), np.where(vv[sm] > 0, 1, 2))
for q, c in zip(range(4), 'kr b'.replace(' ', 'c')): ax[0].plot(uu[sm][qq == q], vv[sm][qq == q], '.', color=c, ms=2)
ax[0].set_xlabel(r"$u'/u_{rms}$"); ax[0].set_ylabel(r"$v'/v_{rms}$"); ax[0].set_xlim(-4, 4); ax[0].set_ylim(-4, 4)
for q, c, l, nm in zip((2, 4, 1, 3), 'rbkc', LS, ('Q2 ejection', 'Q4 sweep', 'Q1', 'Q3')): ax[1].plot(Hs, np.array(Q[q])/abs(tot), color=c, ls=l, label=nm)
ax[1].set_xlabel('hole size $H$'); ax[1].set_ylabel(r"contribution to $\overline{u'v'}/|\overline{u'v'}|$"); ax[1].legend(fontsize=8)
sv(fig, 'ch10_more_quadrant', params=dict(rho=rho, N=Ns))
print({q: Q[q][0]/abs(tot) for q in Q}, 'H=2:', {q: Q[q][20]/abs(tot) for q in Q})
# G Taylor
from scipy.stats import norm
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); r = np.linspace(-1, 3, 600)
for I, c, l in zip((0.05, 0.2, 0.5), 'krb', LS): ax[0].plot(r, norm.pdf(r, 1, I), color=c, ls=l, label=f'$I={I}$')
ax[0].set_xlabel(r'$f/f_0=u_{\rm adv}/U$'); ax[0].set_ylabel('PDF'); ax[0].legend(); ax[0].set_xlim(-0.5, 2.5)
Ig = np.linspace(0.02, 0.8, 100); ax[1].semilogy(Ig, norm.cdf(-1/Ig), 'k-', label=r'$P(u<0)=\Phi(-1/I)$'); ax[1].semilogy(Ig, Ig, 'r--', label='relative broadening $I$')
ax[1].set_xlabel('turbulence intensity $I=u_{rms}/U$'); ax[1].set_ylabel('probability / relative width'); ax[1].legend(fontsize=8); ax[1].set_ylim(1e-6, 2)
sv(fig, 'ch10_more_taylor')
for I in (.05, .1, .2, .3, .5): print(I, norm.cdf(-1/I))
