"""ch34 section 2: CNN, RNN/LSTM gradient flow, attention scaling, positional encoding, cost."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
LS = fs.LS; rng = np.random.default_rng(1)
# ---- CNN: shear-layer derivative filter, equivariance, receptive field
N = 200; y = np.linspace(-1, 1, N); h = y[1]-y[0]; ul = np.tanh((np.arange(-37, N)*h-1+1)/0.15*0+ (np.r_[np.arange(-37,0)*h+y[0], y])/0.15)+0.005*rng.normal(size=N+37); u = ul[37:]
ker = np.array([1, 0, -1])/(2*h)       # cross-correlation kernel (as in CNN libraries): out[i]=sum_j ker[j] u[i+j-1]
corr = lambda s, k: np.array([sum(k[j]*s[i+j-1] for j in range(3)) for i in range(1, len(s)-1)])
du = np.array([(u[i+1]-u[i-1])/(2*h) for i in range(1, N-1)])
sh = 37; u2 = ul[:N]; du2 = np.array([(u2[i+1]-u2[i-1])/(2*h) for i in range(1, N-1)])
eq = np.abs(du[:-sh]-du2[sh:]).max(); print('equivariance err (away from wrap)', eq)
print('peak true slope 1/0.15=', 1/0.15, 'filter peak', du.max(), 'noise std of filtered', du[:40].std(), 'noise std of u', 0.005, 'noise amplification', 0.005/(np.sqrt(2)*h))
L = np.arange(0, 9); rf3 = 2*L+1; rfd = 2**(L+1)-1
print('RF plain', rf3, 'dilated', rfd)
n_img = 256*256; print('dense layer 256x256 -> 256x256 params', float(n_img)**2, 'conv 3x3 64->64', 3*3*64*64)
fig, ax = plt.subplots(1, 3, figsize=(10.4, 3.0))
ax[0].plot(y, u, 'k-', lw=0.8, label='noisy profile $u$'); ax[0].plot(y[1:-1], du/ (1/0.15)*1.0, 'r--', lw=1, label="filter output $/ (1/\\delta)$"); ax[0].set_xlabel('$y$'); ax[0].set_ylabel('$u$ and scaled derivative'); ax[0].legend(fontsize=7, loc='upper left')
ax[1].plot(y[1:-1], du, 'k-', lw=1, label='original'); ax[1].plot(y[1:-1], du2, 'r--', lw=1, label='input shifted'); ax[1].set_xlabel('$y$'); ax[1].set_ylabel('output $(u_{i+1}-u_{i-1})/2h$'); ax[1].legend(fontsize=7, loc='upper left')
ax[2].semilogy(L, rf3, 'k-o', ms=3, label='$3\\times1$ kernels, dilation 1'); ax[2].semilogy(L, rfd, 'r--s', ms=3, label='dilation $2^{\\ell-1}$'); ax[2].set_xlabel('number of layers $L$'); ax[2].set_ylabel('receptive field (points)'); ax[2].legend(fontsize=7, loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch34_cnn')
# ---- RNN / LSTM gradient flow
n = 32; T = 120
def rnn_grad(rho, tanh=False):
    W = rng.normal(size=(n, n))/np.sqrt(n); W *= rho/np.abs(np.linalg.eigvals(W)).max(); h = rng.normal(size=n)*0.5; J = np.eye(n); out = [1.0]
    for t in range(T):
        pre = W@h; D = np.diag(1-np.tanh(pre)**2) if tanh else np.eye(n); J = D@W@J; h = np.tanh(pre) if tanh else pre; out.append(np.linalg.norm(J, 2))
    return np.array(out)
fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.1)); k = np.arange(T+1)
for i, rho in enumerate([0.9, 1.0, 1.1]):
    g = rnn_grad(rho); ax[0].semilogy(k, g, color='krb'[i], ls=LS[i], label=f'$\\rho(W)={rho}$'); print('rnn', rho, 'norm at lag 50,100', g[50], g[100])
g = rnn_grad(1.5, True); ax[0].semilogy(k, g, color='m', ls=LS[3], label='tanh RNN, $\\rho(W)=1.5$'); print('tanh rnn rho1.5 lag 50,100', g[50], g[100])
ax[0].set_xlabel('lag $k$ (steps)'); ax[0].set_ylabel('$\\|\\partial h_T/\\partial h_{T-k}\\|_2$'); ax[0].legend(fontsize=7); ax[0].set_ylim(1e-12, 1e12)
for i, f in enumerate([0.9, 0.99, 0.999]): ax[1].semilogy(k, f**k, color='krb'[i], ls=LS[i], label=f'forget gate $f={f}$'); print('lstm', f, f**50, f**100)
ax[1].set_xlabel('lag $k$ (steps)'); ax[1].set_ylabel('$\\partial c_T/\\partial c_{T-k}=f^k$'); ax[1].legend(fontsize=7, loc='lower left'); ax[1].set_ylim(1e-6, 2)
fig.tight_layout(); fs.save(fig, 'ch34_rnn')
# ---- attention scaling
nk = 64; ds = np.array([4, 16, 64, 256, 1024]); rows = []
def sm(s): e = np.exp(s-s.max(-1, keepdims=True)); return e/e.sum(-1, keepdims=True)
for d in ds:
    q = rng.normal(size=(2000, 1, d)); K = rng.normal(size=(2000, nk, d)); s = (q*K).sum(-1)
    r = []
    for sc in (1.0, 1/np.sqrt(d)):
        a = sm(s*sc); J = np.einsum('bi,bj->bij', a, a)*-1; J[:, np.arange(nk), np.arange(nk)] += a   # softmax Jacobian
        r.append((s.std()*sc, a.max(1).mean(), -(a*np.log(a+1e-300)).sum(1).mean(), np.linalg.norm(J, axis=(1, 2)).mean()))
    rows.append(r); print('d', d, 'unscaled std,maxw,H,|J|', np.round(r[0], 4), 'scaled', np.round(r[1], 4))
rows = np.array(rows)
fig, ax = plt.subplots(1, 3, figsize=(10.4, 3.0))
for j, (lab, c, l) in enumerate([('no scaling', 'r', '--'), ('divide by $\\sqrt{d_k}$', 'k', '-')]):
    ax[0].loglog(ds, rows[:, j, 0], color=c, ls=l, marker='o', ms=3, label=lab); ax[1].semilogx(ds, rows[:, j, 1], color=c, ls=l, marker='o', ms=3, label=lab); ax[2].loglog(ds, rows[:, j, 3], color=c, ls=l, marker='o', ms=3, label=lab)
ax[1].axhline(1/nk, color='0.6', ls=':'); ax[1].text(5, 1/nk+0.02, 'uniform weight $1/64$', fontsize=7)
ax[0].set_xlabel('key dimension $d_k$'); ax[0].set_ylabel('std of softmax input'); ax[1].set_xlabel('key dimension $d_k$'); ax[1].set_ylabel('largest attention weight'); ax[2].set_xlabel('key dimension $d_k$'); ax[2].set_ylabel('Frobenius norm of $\\partial a/\\partial s$')
ax[0].legend(fontsize=7); fig.tight_layout(); fs.save(fig, 'ch34_attn')
# tiny worked attention example
Q = np.array([[1.0, 0.0]]); Kk = np.array([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]]); V = np.array([[10.0, 0.0], [0.0, 10.0], [5.0, 5.0]])
s = Q@Kk.T/np.sqrt(2); a = sm(s); print('worked attention scores', s, 'weights', a, 'output', a@V)
# ---- positional encoding
d = 64; pos = np.arange(64)[:, None]; i = np.arange(d//2)[None]; om = 1/10000**(2*i/d)
PE = np.zeros((64, d)); PE[:, 0::2] = np.sin(pos*om); PE[:, 1::2] = np.cos(pos*om)
print('PE.PE lag0', PE[10]@PE[10], 'depends on lag only:', PE[10]@PE[15], PE[40]@PE[45])
fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.2))
im = ax[0].imshow(PE.T, aspect='auto', origin='lower', cmap='RdBu_r', vmin=-1, vmax=1); ax[0].set_xlabel('position $p$'); ax[0].set_ylabel('dimension index'); plt.colorbar(im, ax=ax[0], label='$PE_{p,j}$')
for j, p in enumerate([10, 30, 50]):
    kk = np.arange(0, 14); ax[1].plot(kk, [PE[p]@PE[p+k]/(d/2) for k in kk], color='krb'[j], ls=LS[j], marker='o', ms=3, label=f'$p={p}$')
ax[1].set_xlabel('offset $k$'); ax[1].set_ylabel('$PE_p\\cdot PE_{p+k}/(d/2)$'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch34_posenc')
# ---- cost scaling
dd = 1024; nn = np.logspace(1, 5, 200)
attn_mix = 2*nn**2*dd; proj = 4*nn*dd**2; ffn = 8*nn*dd**2; rnn = nn*dd**2*2
print('crossover n where 2 n^2 d = 12 n d^2 ->', 6*dd, ' n=2048 mix/rest', 2*2048**2*dd/(12*2048*dd**2), 'n=1e5 mix/rest', 2*1e5**2*dd/(12*1e5*dd**2))
print('MACs/layer n=2048,d=1024: attn mix', 2*2048**2*dd/1e9, 'GMAC; proj+ffn', 12*2048*dd**2/1e9, 'GMAC; score matrix floats per head', 2048**2)
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.2))
ax[0].loglog(nn, attn_mix, 'r--', label='attention scores and mixing $2n^2d$'); ax[0].loglog(nn, proj+ffn, 'k-', label='projections and MLP $12nd^2$'); ax[0].loglog(nn, rnn, 'b-.', label='recurrent layer $nd^2$ (sequential)')
ax[0].axvline(6*dd, color='0.6', ls=':'); ax[0].set_xlabel('sequence length $n$'); ax[0].set_ylabel('multiply-adds per layer ($d=1024$)'); ax[0].legend(fontsize=7, loc='upper left')
nl = np.logspace(1, 5, 100); ax[1].loglog(nl, nl, 'b-.', label='recurrent: $n$'); ax[1].loglog(nl, np.ones_like(nl), 'k-', label='self-attention: 1'); ax[1].loglog(nl, np.log(nl)/np.log(3), 'r--', label='stacked conv, $3\\times1$: $\\log_3 n$')
ax[1].set_xlabel('sequence length $n$'); ax[1].set_ylabel('longest signal path (steps)'); ax[1].legend(fontsize=7); fig.tight_layout(); fs.save(fig, 'ch34_cost')
