import numpy as np, figstyle as fs
plt = fs.plt
rng = np.random.default_rng(7)
def wf(n, P):
    o = np.argsort(n); ns = n[o]
    for m in range(len(n), 0, -1):
        mu = (P+ns[:m].sum())/m
        if mu > ns[m-1]: break
    p = np.zeros(len(n)); p[o[:m]] = mu-ns[:m]; return p
def cap(p, n): return 0.5*np.log2(1+p/n).sum()
n = np.array([1., 2., 4., 8.])
print('P=4: wf', wf(n, 4), cap(wf(n, 4), n), 'equal', cap(np.full(4, 1.), n), 'best only', 0.5*np.log2(1+4/n[0]))
Ps = np.logspace(-1.5, 3, 100)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.2))
Cw = np.array([cap(wf(n, P), n) for P in Ps]); Ce = np.array([cap(np.full(4, P/4), n) for P in Ps]); Cb = 0.5*np.log2(1+Ps/n[0])
a1.semilogx(Ps, Cw-Ce, 'r--', label='equal power'); a1.semilogx(Ps, Cw-Cb, 'b-.', label='best channel only')
a1.set_xlabel('total power $P$'); a1.set_ylabel('loss against water-filling (bit)'); a1.legend(loc='upper right', fontsize=8)
for P in [1, 4, 16, 64]: print('P', P, 'wf', cap(wf(n, P), n), 'equal loss', cap(wf(n, P), n)-cap(np.full(4, P/4), n), 'best loss', cap(wf(n, P), n)-0.5*np.log2(1+P/n[0]))
eps = np.array([0.01, 0.02, 0.05, 0.1, 0.2, 0.4]); T = 3000
for P, ls, c, mk in [(4, '-', 'k', 'o'), (64, '--', 'r', 's')]:
    L = []
    for e in eps:
        l = []
        for _ in range(T):
            ne = n*np.exp(e*rng.standard_normal(4)); l.append(cap(wf(n, P), n)-cap(wf(ne, P), n))
        L.append(np.mean(l))
    L = np.array(L); a2.loglog(eps, L, mk, color=c, ls='none', label=f'simulation, $P={P}$'); a2.loglog(eps, L[0]*(eps/eps[0])**2, color=c, ls=ls, lw=0.8)
    print('P', P, 'loss', L, 'ratio to eps^2', L/eps**2)
a2.set_xlabel(r'estimate error $\epsilon$'); a2.set_ylabel('mean capacity loss (bit)'); a2.legend(loc='lower right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch07_more4_wfmis', params=dict(trials=T))
