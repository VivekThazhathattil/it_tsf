import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(3)
# ---- 1. causal mask and sparse patterns
n, d = 12, 16
Q, K = rng.normal(size=(n, d)), rng.normal(size=(n, d))
S = Q @ K.T / np.sqrt(d)
def sm(S, M):
    S = np.where(M, S, -np.inf); S = S - S.max(1, keepdims=True); E = np.exp(S); return E / E.sum(1, keepdims=True)
i, j = np.indices((n, n))
full = np.ones((n, n), bool); causal = j <= i; local = (np.abs(i - j) <= 2); strided = (i - j) % 4 == 0
sparse = (causal & ((i - j <= 2) | ((i - j) % 4 == 0)))
print('keys per query: full', full.sum(1).mean(), 'causal', causal.sum(1).mean(), 'local', local.sum(1).mean(), 'causal sparse', sparse.sum(1).mean())
print('future weight in full attention (mean over rows, row mass on j>i):', np.mean([sm(S, full)[r, r+1:].sum() for r in range(n-1)]))
print('future weight in causal:', sm(S, causal)[np.triu_indices(n, 1)].sum())
fig, ax = plt.subplots(1, 4, figsize=(8.6, 2.3))
for a, (M, t) in zip(ax, [(full, 'full'), (causal, 'causal'), (local, 'local band'), (sparse, 'causal sparse')]):
    a.imshow(sm(S, M), cmap='Greys', vmin=0, vmax=0.6); a.set_xlabel('key position $j$'); a.text(0.5, 1.02, t, transform=a.transAxes, ha='center', fontsize=9)
ax[0].set_ylabel('query position $i$')
fs.save(fig, 'ch34_ps_mask', params=dict(n=n, d=d, seed=3))
# ---- 2. vanishing gradient
L, w = 40, 64
def run(act, resid=False, s2=None):
    s2 = 0.5 if act == 'tanh' else s2
    a = 1/np.sqrt(L); rng = np.random.default_rng(1); x = rng.normal(size=w); Ws = []; hs = []; zs = []
    h = x
    for l in range(L):
        W = rng.normal(size=(w, w)) * np.sqrt((2 if act == 'relu' else 1) / w) if s2 is None else rng.normal(size=(w, w)) * np.sqrt(s2 / w)
        z = W @ h
        f = {'sigmoid': lambda z: 1/(1+np.exp(-z)), 'tanh': np.tanh, 'relu': lambda z: np.maximum(z, 0)}[act]
        h = (f(z)*a + h) if resid else f(z); Ws.append(W); zs.append(z); hs.append(h)
    g = np.ones(w) / np.sqrt(w); out = []
    for l in reversed(range(L)):
        z = zs[l]
        df = {'sigmoid': lambda z: (1/(1+np.exp(-z)))*(1-1/(1+np.exp(-z))), 'tanh': lambda z: 1-np.tanh(z)**2, 'relu': lambda z: (z > 0)*1.0}[act](z)
        g_new = a*(Ws[l].T @ (df * g)) + g if resid else Ws[l].T @ (df * g)
        out.append(np.linalg.norm(g_new)); g = g_new
    return np.array(out[::-1])
fig, ax = plt.subplots(figsize=(5.2, 3.3))
lay = np.arange(1, L+1)
for (act, r, lab), c, ls in zip([('sigmoid', 0, 'sigmoid'), ('tanh', 0, r'tanh, $\sigma_w^2=0.5$'), ('relu', 0, 'ReLU, He init'), ('relu', 1, r'ReLU + skip, branch $\times L^{-1/2}$')], 'krbc', fs.LS):
    g = run(act, bool(r)); ax.semilogy(lay, g, color=c, ls=ls, label=lab); print(lab, 'grad norm at layer 1 / layer 40:', g[0], g[-1])
ax.set_xlabel('layer index $\\ell$'); ax.set_ylabel('gradient norm (output: 1)'); ax.legend()
fs.save(fig, 'ch34_ps_vanish', params=dict(L=L, w=w, seed=1))
