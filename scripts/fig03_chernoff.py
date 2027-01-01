from figstyle import *
from scipy.stats import binom
from scipy.special import gammaln, logsumexp
th0, th1 = 0.3, 0.6
P0 = np.array([1-th0, th0]); P1 = np.array([1-th1, th1])
lam = np.linspace(0, 1, 2001)
Pl = lambda l: (P0**(1-l)*P1**l)/np.sum(P0**(1-l)*P1**l)
logZ = np.array([np.log2(np.sum(P0**(1-l)*P1**l)) for l in lam])
D = lambda p, q: np.sum(p*np.log2(p/q))
D0 = np.array([D(Pl(l), P0) for l in lam]); D1 = np.array([D(Pl(l), P1) for l in lam])
il = np.argmin(logZ); ls = lam[il]; C = -logZ[il]
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.1))
ax[0].plot(lam, -logZ, 'r-', label=r'$-\log_2 Z(\lambda)$'); ax[0].plot(lam, D0, 'k--', label=r'$D(P_\lambda\|P_0)$'); ax[0].plot(lam, D1, 'b-.', label=r'$D(P_\lambda\|P_1)$')
ax[0].plot([ls], [C], 'ko', ms=4); ax[0].axvline(ls, color='0.6', lw=0.6); ax[0].text(ls+0.02, 0.01, r'$\lambda^*=%.3f$' % ls, fontsize=8)
ax[0].set_xlabel(r'$\lambda$'); ax[0].set_ylabel('bits'); ax[0].set_xlim(0, 1); ax[0].set_ylim(0, 0.3); ax[0].set_xticks([0, 0.25, 0.5, 0.75, 1]); ax[0].set_yticks([0, 0.1, 0.2, 0.3]); ax[0].legend(fontsize=7, loc='upper center')
ax[0].set_xticklabels(['0.00', '0.25', '0.50', '0.75', '1.00']); ax[0].set_yticklabels(['0.0', '0.1', '0.2', '0.3'])
# exact exponents vs n
ns = np.arange(2, 801, 2); al = []; be = []; bay = []
for n in ns:
    k = np.arange(n+1); thr = k*np.log(th1/th0)+(n-k)*np.log((1-th1)/(1-th0))
    a = binom.logpmf(k, n, th0)[thr >= 0]; b = binom.logpmf(k, n, th1)[thr < 0]
    la = logsumexp(a)/np.log(2); lb = logsumexp(b)/np.log(2); al.append(-la/n); be.append(-lb/n); bay.append(-np.logaddexp2(la-1, lb-1)/n)
ax[1].plot(ns, al, 'k--', label=r'$-\frac{1}{n}\log\alpha_n$'); ax[1].plot(ns, be, 'b-.', label=r'$-\frac{1}{n}\log\beta_n$'); ax[1].plot(ns, bay, 'r-', label=r'$-\frac{1}{n}\log P_e$ (equal priors)')
ax[1].axhline(C, color='0.4', ls=':', lw=1); ax[1].text(420, C-0.014, r'$C(P_0,P_1)=%.4f$' % C, fontsize=8)
ax[1].set_xlabel(r'$n$'); ax[1].set_ylabel('exponent (bits)'); ax[1].set_xlim(0, 800); ax[1].set_ylim(0, 0.2); ax[1].set_xticks([0, 200, 400, 600, 800]); ax[1].set_yticks([0, 0.05, 0.1, 0.15, 0.2]); ax[1].set_yticklabels(['0.00', '0.05', '0.10', '0.15', '0.20']); ax[1].legend(fontsize=7, loc='upper right')
fig.tight_layout(); save(fig, 'ch03_chernoff', params=dict(th0=th0, th1=th1, lam_star=ls, C=C))
# exponent trade-off curve
fig, ax = plt.subplots(figsize=(4.6, 3.6))
ax.plot(D0, D1, 'r-'); ax.plot([D(P0, P1)], [0], 'ko', ms=4); ax.plot([0], [D(P1, P0)], 'ko', ms=4)
ax.plot([C], [C], 'bs', ms=5); ax.plot([0, 0.3], [0, 0.3], 'k:', lw=0.7)
ax.text(D(P0, P1)-0.01, 0.01, r'Stein: $(D(P_1\|P_0)$' if False else r'$(D(P_{1}\|P_0),0)$', fontsize=8, ha='right')
ax.text(0.005, D(P1, P0)+0.008, r'$(0,D(P_0\|P_1))$', fontsize=8)
ax.text(C+0.01, C-0.025, r'Chernoff $(C,C)$', fontsize=8)
ax.set_xlabel(r'$E_\alpha=D(P_\lambda\|P_0)$ (bits): exponent of $\alpha_n$'); ax.set_ylabel(r'$E_\beta=D(P_\lambda\|P_1)$ (bits): exponent of $\beta_n$')
ax.set_xlim(0, 0.3); ax.set_ylim(0, 0.3); ax.set_aspect('equal'); ax.set_xticks([0, 0.1, 0.2, 0.3]); ax.set_yticks([0, 0.1, 0.2, 0.3]); ax.set_xticklabels(['0.0', '0.1', '0.2', '0.3']); ax.set_yticklabels(['0.0', '0.1', '0.2', '0.3'])
fig.tight_layout(); save(fig, 'ch03_tradeoff', params=dict(th0=th0, th1=th1))
print(ls, C, D(P0, P1), D(P1, P0), al[-1], bay[-1])
