"""Numbers and figures for batch ps6 (G-group transformer basics). Prints every number quoted in notes/onenote/ps6.tex."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, collections
np.set_printoptions(precision=3, suppress=False)
sm = lambda s: (lambda e: e / e.sum(-1, keepdims=True))(np.exp(s - s.max(-1, keepdims=True)))
print('--- G1 bigram'); toks = 'the flow is turbulent . the flow is laminar . the jet is turbulent .'.split()
c = collections.Counter(zip(toks[:-1], toks[1:])); print(c)
print('--- G7 attention hand example')
X = np.array([[1, 0], [0, 1], [1, 1.]]); WQ = np.array([[1, 0], [1, 1.]]); WK = np.array([[1, 1], [0, 1.]]); WV = np.array([[2, 0], [0, 1.]])
Q, K, V = X @ WQ, X @ WK, X @ WV; S = Q @ K.T / np.sqrt(2); A = sm(S); print('Q', Q, 'K', K, 'V', V, 'S', S, 'A', A, 'out', A @ V, sep='\n')
print('--- G6 full block')
E = np.array([[1, 0], [0, 1], [1, 1], [-1, 1.]])  # the, flow, is, jet
Wo = np.array([[1, 0], [0, 1.]]); W1 = np.array([[1, -1, 0.5, 0], [0, 1, 1, -1.]]); W2 = np.array([[1, 0], [0, 1], [1, 1], [-1, 0.5]])
ln = lambda h: (h - h.mean(-1, keepdims=True)) / np.sqrt(h.var(-1, keepdims=True) + 1e-5)
x3 = E[[0, 1, 2]]; Q, K, V = x3 @ WQ, x3 @ WK, x3 @ WV; M = np.tril(np.ones((3, 3))); S = Q @ K.T / np.sqrt(2); S = np.where(M > 0, S, -1e9); A = sm(S)
h1 = x3 + (A @ V) @ Wo; z = ln(h1); f = np.maximum(z @ W1, 0) @ W2; h2 = h1 + f
print('A causal', A, 'h1', h1, 'ln', z, 'ffn', f, 'h2', h2, sep='\n'); lg = h2[-1] @ E.T; print('logits', lg, 'p', sm(lg))
print('--- G10 backprop 2-2-1')
x = np.array([1, 2.]); W1b = np.array([[0.5, -0.5], [1, 0.5]]); w2 = np.array([1, -1.]); t = 1.
def fwd(W1b, w2):
    z = W1b @ x; h = np.tanh(z); y = w2 @ h; return z, h, y, .5 * (y - t) ** 2
z, h, y, L = fwd(W1b, w2); print('z', z, 'h', h, 'y', y, 'L', L)
dy = y - t; dw2 = dy * h; dh = dy * w2; dz = dh * (1 - h ** 2); dW1 = np.outer(dz, x); print('dy', dy, 'dw2', dw2, 'dz', dz, 'dW1', dW1)
fd = np.zeros((2, 2))
for i in range(2):
    for j in range(2):
        P = W1b.copy(); P[i, j] += 1e-6; fd[i, j] = (fwd(P, w2)[3] - L) / 1e-6
print('fd dW1', fd)
print('--- G8 regression'); xs = np.array([1, 2, 3.]); ys = np.array([2, 3, 5.]); b1, b0 = np.polyfit(xs, ys, 1); print(b1, b0, ((ys - b1 * xs - b0) ** 2).sum())
w = np.zeros(2)
for s in range(3):
    r = w[0] * xs + w[1] - ys; g = np.array([(r * xs).mean(), r.mean()]); w = w - 0.1 * g; print('gd', s + 1, g, w, .5 * ((w[0] * xs + w[1] - ys) ** 2).mean())
print('--- G11 rank collapse'); rng = np.random.default_rng(1); n, d, Lr = 8, 32, 24
def spread(X): return np.linalg.norm(X - X.mean(0)) / np.linalg.norm(X)
def run(mlp):
    X = rng.standard_normal((n, d)); out = [spread(X)]
    for l in range(Lr):
        Wq, Wk = rng.standard_normal((2, d, d)) / np.sqrt(d) * 1.0; Wv = rng.standard_normal((d, d)) / np.sqrt(d)
        Y = sm(X @ Wq @ (X @ Wk).T / np.sqrt(d)) @ X @ Wv
        if mlp:
            X = X + Y; W1 = rng.standard_normal((d, 4 * d)) / np.sqrt(d); W2 = rng.standard_normal((4 * d, d)) / np.sqrt(4 * d); X = X + np.maximum(ln(X) @ W1, 0) @ W2
        else: X = Y
        out.append(spread(X))
    return np.array(out)
ra = np.mean([run(False) for _ in range(20)], 0); rb = np.mean([run(True) for _ in range(20)], 0); print('attn only', ra[[0, 1, 4, 8, 12, 24]], 'with res+mlp', rb[[0, 1, 4, 8, 12, 24]])
fig, ax = fs.plt.subplots(); l = np.arange(Lr + 1); ax.semilogy(l, ra, 'k-', label='attention only'); ax.semilogy(l, rb, 'r--', label='residual + LayerNorm + MLP')
ax.set_xlabel('layer $\\ell$'); ax.set_ylabel('relative token spread $\\Delta_\\ell$'); ax.legend(); fs.save(fig, 'ch34_ps_rankcollapse', params=dict(n=n, d=d, layers=Lr, runs=20))
print('--- G13 POD embedding'); xg = np.linspace(0, 20, 200); T = 60; U = []
ph = np.linspace(0, 2 * np.pi * 5, T, endpoint=False)
for p in ph: U.append(np.exp(-(xg - 10) ** 2 / 40) * np.cos(0.8 * xg - p) + 0.3 * np.exp(-(xg - 10) ** 2 / 40) * np.cos(1.6 * xg - 2 * p))
U = np.array(U); U -= U.mean(0); u, s, vt = np.linalg.svd(U, full_matrices=False); en = s ** 2 / (s ** 2).sum(); print('energy', en[:4], 'cum2', en[:2].sum())
a = U @ vt[:3].T; recon = a[:, :2] @ vt[:2]; print('rel err 2 modes', np.linalg.norm(U - recon) / np.linalg.norm(U), 'raw dim', U.shape[1])
fig, (a1, a2) = fs.plt.subplots(1, 2, figsize=(7.6, 3.2)); a1.semilogy(np.arange(1, 7), en[:6], 'ko-'); a1.set_ylim(1e-3, 1); a1.set_xlabel('mode number $m$'); a1.set_ylabel('energy fraction')
a2.plot(a[:, 0], a[:, 1], 'k.-', lw=0.6); a2.plot(a[:1, 0], a[:1, 1], 'ro'); a2.set_xlabel('$a_1$'); a2.set_ylabel('$a_2$'); a2.set_aspect('equal'); fs.save(fig, 'ch34_ps_podembed', params=dict(T=T, N=200))
print('--- G15 permutation'); rng = np.random.default_rng(3); dd = 8; Ev = rng.standard_normal((3, dd)); Wq_, Wk_, Wv_ = rng.standard_normal((3, dd, dd)) / np.sqrt(dd)
def att(X): return sm((X @ Wq_) @ (X @ Wk_).T / np.sqrt(dd)) @ (X @ Wv_)
pos = lambda n: np.array([[np.sin(p / 10000 ** (i / dd)) if k == 0 else np.cos(p / 10000 ** (i / dd)) for i in range(0, dd, 2) for k in (0, 1)] for p in range(n)])
Xa = Ev[[0, 1, 2]]; Xb = Ev[[2, 1, 0]]; oa, ob = att(Xa), att(Xb); print('perm equivariance err', np.abs(ob - oa[[2, 1, 0]]).max(), 'out token0 vs:', np.abs(oa[0] - ob[2]).max())
pa, pb = att(Xa + pos(3)), att(Xb + pos(3)); print('with PE: first-token out differs', np.abs(pa[0] - pb[2]).max(), 'bag mean same w/o PE', np.abs(oa.mean(0) - ob.mean(0)).max(), 'with PE', np.abs(pa.mean(0) - pb.mean(0)).max())
print('--- G21 rank'); R = rng.standard_normal((64, 64)); sv = np.linalg.svd(R, compute_uv=False)
for dk in (1, 8, 16, 32, 64): print(dk, np.sqrt((sv[dk:] ** 2).sum() / (sv ** 2).sum()))
print('--- G22 kernel'); q = np.array([1, 0.]); ks = [np.array([1, 0.]), np.array([2, 0.]), np.array([0, 1.]), np.array([-1, 0.])]
for k in ks: print(k, q @ k, q @ k / np.linalg.norm(k) / np.linalg.norm(q), np.exp(-np.linalg.norm(q - k) ** 2 / 2))
sc = np.array([q @ k for k in ks]); print('softmax', sm(sc)); 
print('--- G20 asym'); Wq2 = np.array([[1, 0], [0, 0.]]); Wk2 = np.array([[0, 1.], [0, 0]])
Xt = np.array([[1, 0], [0, 1.]]); print('single W symmetric', (Xt @ Wq2) @ (Xt @ Wq2).T, 'sep', (Xt @ Wq2) @ (Xt @ Wk2).T)
