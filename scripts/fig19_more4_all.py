"""Round 4 figures for ch19: receive-antenna scaling, bandwidth vs antennas, Jakes correlation, Rician K estimation."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
from scipy.special import j0
from scipy.optimize import brentq
rng = np.random.default_rng(7)
cn = lambda *s: (rng.standard_normal(s)+1j*rng.standard_normal(s))/np.sqrt(2)
def ecap(nt, nr, rho, M=4000):
    H = cn(M, nr, nt); A = np.eye(nr)+rho/nt*H@H.conj().transpose(0, 2, 1)
    return np.mean(np.log2(np.linalg.det(A).real))
# 1 receive antennas with fixed nt
rho = 10.; nrs = np.array([1, 2, 3, 4, 6, 8, 12, 16]); res = {}
fig, ax = plt.subplots()
for nt, c, ls in ((1, 'k', '-'), (2, 'r', '--'), (4, 'b', '-.'), (8, 'c', ':')):
    res[nt] = np.array([ecap(nt, n, rho) for n in nrs]); ax.plot(nrs, res[nt], c+ls, marker='o', ms=3, label='$n_t=%d$' % nt)
    print('nt', nt, np.round(res[nt], 3))
ax.plot(nrs, np.log2(1+rho*nrs), 'g-', lw=0.8, label='$\\log_2(1+\\rho n_r)$ (array-gain estimate)')
ax.set_xlabel('number of receive antennas $n_r$'); ax.set_ylabel('ergodic capacity (bit per use)'); ax.legend(loc='upper left', fontsize=8); fig.tight_layout(); fs.save(fig, 'ch19_more4_nr', params=dict(rho=rho))
print('nt=1,nr=16 closed', np.log2(1+rho*16), 'check nt=nr=4 ->', ecap(4, 4, rho), 'min(nt,nr)*log2 slope')
# 2 bandwidth vs antennas
snrs_db = np.array([-10, 0, 10, 20, 30]); rows = []
for sd in snrs_db:
    r0 = 10**(sd/10); base = np.log2(1+r0) if False else ecap(1, 1, r0, 20000)
    opts = {'double bandwidth': 2*np.log2(1+r0/2) if False else 2*ecap(1, 1, r0/2, 20000), '1x2 (second receive antenna)': ecap(1, 2, r0, 20000),
            '2x1 (second transmit antenna, no CSIT)': ecap(2, 1, r0, 20000), '2x2': ecap(2, 2, r0, 20000)}
    rows.append([base]+[v/base for v in opts.values()]); print(sd, 'base', round(base, 4), {k: round(v/base, 3) for k, v in opts.items()})
rows = np.array(rows); fig, ax = plt.subplots()
for j, (lab, c, ls) in enumerate((('double bandwidth', 'k', '-'), ('second receive antenna ($1\\times2$)', 'r', '--'), ('second transmit antenna ($2\\times1$, no CSIT)', 'b', '-.'), ('$2\\times2$', 'c', ':'))):
    ax.plot(snrs_db, rows[:, j+1], c+ls, marker='o', ms=3, label=lab)
ax.set_xlabel('reference SNR $\\rho_0$ (dB)'); ax.set_ylabel('relative bit rate'); ax.legend(loc='upper right', fontsize=8); ax.set_ylim(0.8, 2.6)
fig.tight_layout(); fs.save(fig, 'ch19_more4_bwant')
# 3 Jakes autocorrelation
x0 = brentq(lambda x: j0(x)-0.5, 0.5, 2.4); x9 = brentq(lambda x: j0(x)-0.9, 0.1, 1.0); xz = brentq(j0, 1, 3)
print('J0=0.5 at x', x0, 'tau fD', x0/(2*np.pi), ' J0=0.9 at', x9, x9/(2*np.pi), ' first zero', xz, xz/(2*np.pi))
fD = 1.0; tau = np.linspace(0, 3, 121); Mw = 64; R = 4000
th = rng.uniform(0, 2*np.pi, (R, Mw)); ph = rng.uniform(0, 2*np.pi, (R, Mw))
mc = np.array([np.mean(np.sum(np.exp(1j*(2*np.pi*fD*t*np.cos(th)+ph))*np.exp(-1j*ph), axis=1)/Mw).real for t in tau])
fig, ax = plt.subplots()
ax.plot(tau, j0(2*np.pi*fD*tau), 'k-', label='$J_0(2\\pi f_D\\tau)$'); ax.plot(tau[::4], mc[::4], 'ro', ms=3, label='simulation, 64 plane waves')
ax.plot(tau, np.exp(-tau*np.log(2)/(x0/(2*np.pi))), 'b-.', label='exponential with the same half-correlation lag'); ax.axhline(0.5, color='g', ls=':'); ax.axhline(0, color='0.5', lw=0.5)
ax.set_xlabel('lag $\\tau$ in units of $1/f_D$'); ax.set_ylabel('correlation $\\mathrm{Re}\\,\\mathbb{E}[h(t)h^*(t+\\tau)]$'); ax.legend(loc='upper right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch19_more4_jakes')
from scipy.optimize import minimize_scalar
m_ = minimize_scalar(j0, bounds=(3, 5), method='bounded'); print('J0 minimum', m_.x, m_.fun, m_.x/(2*np.pi))
print('MC max err vs J0', np.max(abs(mc-j0(2*np.pi*fD*tau))))
# 4 Rician K estimation
Kt = 3.0
def power_samples(K, N):
    h = np.sqrt(K/(K+1))+np.sqrt(1/(K+1))*cn(N); return abs(h)**2
def Khat(g):
    c = np.var(g)/np.mean(g)**2
    return 0. if c >= 1 else ((1-c)+np.sqrt(1-c))/c
print('check estimator on huge sample', Khat(power_samples(Kt, 4000000)), 'CV2 formula', (1+2*Kt)/(1+Kt)**2)
Ns = np.array([30, 100, 300, 1000, 3000]); q = []
for N in Ns:
    kk = np.array([Khat(power_samples(Kt, N)) for _ in range(3000)]); q.append(np.percentile(kk, [5, 50, 95])); print('N', N, np.round(q[-1], 2), 'frac Khat=0', np.mean(kk == 0))
q = np.array(q)
Ks = np.array([0, 0.5, 1, 2, 3, 5, 10, 20, 50]); cap = []
for K in Ks:
    g = power_samples(K, 600000); cap.append(np.mean(np.log2(1+10*g)))
print('capacity vs K (rho=10)', dict(zip(Ks, np.round(cap, 3))), 'AWGN', np.log2(11))
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.2))
axs[0].semilogx(Ns, q[:, 1], 'k-', marker='o', ms=3, label='median'); axs[0].semilogx(Ns, q[:, 0], 'r--', label='5% and 95% quantiles'); axs[0].semilogx(Ns, q[:, 2], 'r--')
axs[0].axhline(Kt, color='b', ls='-.', label='true $K=3$'); axs[0].set_xlabel('number of samples $N$'); axs[0].set_ylabel('estimate $\\hat K$'); axs[0].legend(loc='upper right', fontsize=8)
axs[1].semilogx(Ks[1:], cap[1:], 'k-', marker='o', ms=3, label='Rician, $\\rho=10$'); axs[1].axhline(cap[0], color='r', ls='--', label='Rayleigh ($K=0$)'); axs[1].axhline(np.log2(11), color='b', ls='-.', label='AWGN')
axs[1].set_ylim(2.85, 3.5); axs[1].set_xlabel('Rician factor $K$'); axs[1].set_ylabel('ergodic capacity (bit per use)'); axs[1].legend(loc='center right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch19_more4_rician', params=dict(Kt=Kt))
