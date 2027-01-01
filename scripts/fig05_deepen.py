"""Extra explanatory figures for chapter 05 (converse, feedback, states, Gaussian channel)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt, LS
from scipy.stats import binom, norm
from scipy.special import gammaln
h2 = lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
# 1. number of flips in a BSC block
n, d = 100, 0.11
fig, ax = plt.subplots(figsize=(5.2, 2.8)); k = np.arange(0, 31)
ax.bar(k, binom.pmf(k, n, d), color='0.75', edgecolor='k', lw=0.5)
ax.axvspan(n*d-2*np.sqrt(n*d*(1-d)), n*d+2*np.sqrt(n*d*(1-d)), alpha=0.15, color='r')
ax.axvline(n*d, color='r', ls='--'); ax.set_xlabel('number of flipped bits $w$ in a block of $n=100$'); ax.set_ylabel('probability')
fs.save(fig, 'ch05_bsc_flips', params=dict(n=n, delta=d))
# 2. exponent of wrong-codeword acceptance
fig, ax = plt.subplots(figsize=(5.2, 3.0)); ns = np.arange(20, 2001, 20)
for dl, c, ls in [(0.11, 'k', '-'), (0.2, 'r', '--')]:
    ex = []
    for nn in ns:
        kk = int(np.floor(dl*nn)); ex.append(-np.log2(binom.cdf(kk, nn, 0.5))/nn)
    ax.plot(ns, ex, c=c, ls=ls, label=r'$\delta=%.2f$' % dl); ax.axhline(1-h2(dl), c=c, ls=':', lw=0.8)
ax.set_xlabel('block length $n$'); ax.set_ylabel(r'$-\frac{1}{n}\log_2\Pr[\mathrm{wrong\ word\ passes}]$'); ax.legend(); ax.set_ylim(0, 1)
fs.save(fig, 'ch05_pass_exponent', params=dict(deltas=[0.11, 0.2]))
# 3. PAM bumps
fig, ax = plt.subplots(figsize=(5.6, 2.6)); sg = 1.0; lv = np.array([-3, -1, 1, 3])*1.5*sg; x = np.linspace(-9, 9, 800)
for a, c in zip(lv, 'krbm'): ax.plot(x, norm.pdf(x, a, sg), c=c)
for t in [-3, 0, 3]: ax.axvline(t*sg, c="0.5", ls=":")
ax.set_xlabel('received value $y$ (units of $\\sigma$)'); ax.set_ylabel('density $f(y|x)$')
fs.save(fig, 'ch05_pam_bumps', params=dict(spacing_sigma=3.0))
# 4. SNR vs bits and the 6 dB rule
fig, ax = plt.subplots(figsize=(5.2, 3.2)); sd = np.linspace(0, 40, 200); snr = 10**(sd/10)
ax.plot(sd, 0.5*np.log2(1+snr), 'k', label=r'capacity $\frac{1}{2}\log_2(1+\mathrm{SNR})$')
bb = np.arange(1, 8); ax.plot(4.77+6.02*bb, bb, 'rs', label=r'$M=2^b$-PAM, $d=6\sigma$')
ax.set_xlabel('SNR (dB)'); ax.set_ylabel('bits per real channel use'); ax.legend()
fs.save(fig, 'ch05_snr_bits')
# 5. Jensen gap for state-dependent BSC
fig, ax = plt.subplots(figsize=(5.0, 3.2)); dl = np.linspace(0.001, 0.5, 300)
ax.plot(dl, 1-h2(dl), 'k'); a, b = 0.01, 0.3
ax.plot([a, b], [1-h2(a), 1-h2(b)], 'r--'); ax.plot([a, b], [1-h2(a), 1-h2(b)], 'ro')
ax.plot(0.155, 0.5*((1-h2(a))+(1-h2(b))), 'rs'); ax.plot(0.155, 1-h2(0.155), 'bs')
ax.set_xlabel(r'crossover probability $\delta$'); ax.set_ylabel(r'$C=1-h(\delta)$ (bit/use)')
fs.save(fig, 'ch05_csi_jensen', params=dict(deltas=[a, b]))
# 6. feedback ARQ: uses to deliver 1000 bits over BEC(0.2)
rng = np.random.default_rng(1); eps = 0.2
u = rng.geometric(1-eps, size=(5000, 1000)).sum(1)
fig, ax = plt.subplots(figsize=(5.2, 2.8)); ax.hist(u, bins=40, color='0.75', edgecolor='k', lw=0.5, density=True)
ax.axvline(1250, c='r', ls='--'); ax.set_xlabel('channel uses needed to deliver 1000 bits'); ax.set_ylabel('probability density')
fs.save(fig, 'ch05_arq_uses', params=dict(eps=eps, trials=5000, mean=float(u.mean()), sd=float(u.std())))
print('ARQ mean sd', u.mean(), u.std())
# 7. constraint sets in n=2
fig, ax = plt.subplots(figsize=(3.6, 3.6)); t = np.linspace(0, 2*np.pi, 300); A = 1
ax.fill([-A, A, A, -A], [-A, -A, A, A], color='b', alpha=0.15); ax.plot([-A, A, A, -A, -A], [-A, -A, A, A, -A], 'b')
ax.plot(np.sqrt(2)*np.cos(t), np.sqrt(2)*np.sin(t), 'r--'); ax.plot([np.sqrt(2)], [0], 'ko'); ax.plot([1], [1], 'ks')
ax.set_aspect('equal'); ax.set_xlabel('$x_1/A$'); ax.set_ylabel('$x_2/A$')
fs.save(fig, 'ch05_constraint_sets')
