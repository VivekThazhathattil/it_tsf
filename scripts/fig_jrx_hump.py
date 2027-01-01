"""jrx item 1: humps in empirical degree distributions: (a) mixture of a Poisson bulk and a power-law tail, (b) preferential attachment with a degree cap."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(3)
def logbin(k, nb=25):
    k = k[k >= 1]; e = np.unique(np.round(np.logspace(0, np.log10(k.max()+1), nb+1)).astype(int)); h = np.histogram(k, bins=e)[0]
    w = np.diff(e); c = np.sqrt(e[:-1]*(e[1:]-1).clip(1)); return c[h > 0], (h/w/len(k))[h > 0]
n = 200000; alpha = 2.5; kmin = 3
u = rng.random(int(0.5*n)); tail = np.floor((kmin-0.5)*(1-u)**(-1/(alpha-1))+0.5).astype(int)   # discrete power law k>=3, exponent 2.5
bulk = rng.poisson(30, n-len(tail)); mix = np.concatenate([bulk, tail])
pure = np.floor((kmin-0.5)*(1-rng.random(n))**(-1/(alpha-1))+0.5).astype(int)
def pa_cap(N, m, K):
    deg = np.zeros(N, int); deg[:m+1] = m; urn = [i for i in range(m+1) for _ in range(m)]
    for v in range(m+1, N):
        t = set()
        while len(t) < m:
            c = urn[rng.integers(len(urn))]
            if deg[c] < K: t.add(c)
        for c in t: deg[c] += 1; urn.append(c)
        deg[v] = m; urn.extend([v]*m)
    return deg
N = 60000; m, K = 3, 60
cap = pa_cap(N, m, K); free = pa_cap(N, m, 10**9)
print('mixture: peak of log-binned pdf at k', logbin(mix)[0][np.argmax(logbin(mix)[1][logbin(mix)[0] > 8])+np.sum(logbin(mix)[0] <= 8)])
print('pure tail tail-exponent via MLE (k>=5):', 1+len(pure[pure >= 5])/np.sum(np.log((pure[pure >= 5])/4.5)))
print('free share k>=60: %.4f' % (free >= 60).mean())
print('mixture density at peak vs power law there'); cm,pm=logbin(mix); cp,pp=logbin(pure); i=np.argmax(pm*(cm>10)*(cm<80)); print(cm[i],pm[i],np.interp(cm[i],cp,pp))
print('capped: share of nodes with degree exactly K=%d: %.4f; share with k>=K-5: %.4f; free max degree %d, capped max %d' % (K, (cap == K).mean(), (cap >= K-5).mean(), free.max(), cap.max()))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.2))
c, p = logbin(pure); ax[0].loglog(c, p, 'k-o', ms=3, label='power law')
c, p = logbin(mix); ax[0].loglog(c, p, 'r--s', ms=3, label='Poisson + power law')
ax[0].set_xlabel('degree $k$'); ax[0].set_ylabel('density per unit $k$'); ax[0].legend(loc='lower left', borderpad=0.2, handlelength=1.5)
c, p = logbin(free); ax[1].loglog(c, p, 'k-o', ms=3, label='no cap')
c, p = logbin(cap); ax[1].loglog(c, p, 'b-.^', ms=3, label='cap $K=60$')
ax[1].set_xlabel('degree $k$'); ax[1].set_ylabel('density per unit $k$'); ax[1].legend(loc='upper right')
ax[0].text(0.9, 0.9, '(a)', transform=ax[0].transAxes); ax[1].text(0.03, 0.05, '(b)', transform=ax[1].transAxes)
fig.subplots_adjust(wspace=0.32)
fs.save(fig, 'ch36_jrx_hump', params=dict(n=n, alpha=alpha, N=N, m=m, K=K, seed=3))
