import numpy as np, figstyle as fs
from scipy.optimize import minimize_scalar
plt = fs.plt; LS = fs.LS
def hb(p): p = np.clip(p, 1e-15, 1-1e-15); return -p*np.log2(p)-(1-p)*np.log2(1-p)
# ---- Z-channel
def Iz(q, p): return hb((1-p)*q) - q*hb(p)
def Cz(p): return np.log2(1+(1-p)*p**(p/(1-p)))
def qz(p): return 1/((1-p)*(1+2**(hb(p)/(1-p))))
fig, ax = plt.subplots(); q = np.linspace(0, 1, 401)
for p, c, l in zip([0.2, 0.5, 0.8], 'rbk', LS):
    ax.plot(q, Iz(q, p), c, ls=l, label=r'$p=%.1f$' % p)
    r = minimize_scalar(lambda x: -Iz(x, p), bounds=(0, 1), method='bounded')
    ax.plot(r.x, -r.fun, c+'o'); print('Z p', p, 'q*', r.x, qz(p), 'C', -r.fun, Cz(p), 'I(q=.5)', Iz(.5, p))
ax.set_xlabel('$q=\\Pr(X=1)$'); ax.set_ylabel('$I(X;Y)$ (bit)'); ax.legend(); fs.save(fig, 'ch05_more5_zchan', params=dict(p=[.2, .5, .8]))
# ---- cascade of BSCs
rng = np.random.default_rng(1)
d = 0.1; N = 10**6; x = rng.integers(0, 2, N); y = x.copy()
for n in range(1, 6):
    y = y ^ (rng.random(N) < d); dn = (1-(1-2*d)**n)/2
    print('casc n', n, 'delta_n', dn, 'MC', np.mean(x != y), 'C_n', 1-hb(dn))
fig, ax = plt.subplots(); n = np.arange(0, 31)
for d, c, l in zip([0.02, 0.1, 0.25], 'rbk', LS):
    dn = (1-(1-2*d)**n)/2; ax.semilogy(n, 1-hb(dn), c, ls=l, label=r'$\delta=%.2f$' % d)
    ax.semilogy(n[3:], (1-2*d)**(2*n[3:])/(2*np.log(2)), c, ls=':', lw=0.8)
    print('delta', d, 'n_half', [k for k in range(1, 200) if 1-hb((1-(1-2*d)**k)/2) < 0.5*(1-hb(d))][0])
ax.set_ylim(1e-6, 1.2); ax.set_xlabel('number of cascaded BSC stages $n$'); ax.set_ylabel('end-to-end capacity $C_n$ (bit/use)'); ax.legend(); fs.save(fig, 'ch05_more5_cascade')
# ---- average vs maximal error, random code on BSC
d = 0.11; n = 15; M = 32; T = 6000
rng = np.random.default_rng(7); cw = rng.integers(0, 2, (M, n))
err = np.zeros(M)
for m in range(M):
    z = rng.random((T, n)) < d; r = cw[m] ^ z
    dist = (r[:, None, :] != cw[None]).sum(2) + 1e-3*rng.random((T, M))
    err[m] = np.mean(dist.argmin(1) != m)
srt = np.sort(err); sub = srt[:M//2]
print('code: R', np.log2(M)/n, 'C', 1-hb(d), 'avg', err.mean(), 'max', err.max(), 'median', np.median(err), 'expurg max', sub.max(), 'expurg avg', sub.mean())
fig, ax = plt.subplots(); ax.hist(err, bins=np.linspace(0, err.max()+0.01, 25), color='0.7', edgecolor='k')
ax.axvline(err.mean(), color='r', ls='--', label='average $%.3f$' % err.mean()); ax.axvline(err.max(), color='b', ls='-.', label='maximum $%.3f$' % err.max())
ax.axvline(sub.max(), color='g', ls=':', label='maximum after dropping worst half $%.3f$' % sub.max())
ax.set_xlabel('error probability of one codeword $\\lambda_m$'); ax.set_ylabel('number of codewords'); ax.set_ylim(0, 13); ax.legend(loc='upper left', framealpha=1); fs.save(fig, 'ch05_more5_avgmax', params=dict(n=n, M=M, delta=d, T=T))
# ---- BSC vs BEC
fig, ax = plt.subplots(); x = np.linspace(0, 1, 401)
ax.plot(x, 1-hb(x), 'k-', label='BSC($\\delta$): $1-h_b(\\delta)$'); ax.plot(x, 1-x, 'r--', label='BEC($\\varepsilon$): $1-\\varepsilon$')
ax.plot([0.11], [1-hb(.11)], 'ko'); ax.plot([.11], [.89], 'ro'); ax.plot([hb(.11)], [1-hb(.11)], 'rs')
ax.set_xlabel('flip probability $\\delta$ or erasure probability $\\varepsilon$'); ax.set_ylabel('capacity (bit/use)'); ax.legend(loc='upper center'); fs.save(fig, 'ch05_more5_bscbec')
print('BSC .11', 1-hb(.11), 'h', hb(.11), 'BSC .9', 1-hb(.9), 'BSC .5', 1-hb(.5))
