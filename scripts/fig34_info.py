"""ch34 section 4: cross-entropy, MI estimators, information bottleneck, rate-distortion VAE, MDL and compression."""
import numpy as np, sys, os, zlib, bz2, lzma, figstyle as fs
import matplotlib.pyplot as plt
from collections import defaultdict
LS = fs.LS; rng = np.random.default_rng(3)
sigm = lambda z: 1/(1+np.exp(-z))
# ---- cross-entropy vs squared error on a logistic output
z = np.linspace(-8, 4, 400); p = sigm(z); gce = p-1; gmse = (p-1)*p*(1-p)
print('grad at z=-6: CE', sigm(-6.)-1, 'MSE', (sigm(-6.)-1)*sigm(-6.)*(1-sigm(-6.)))
xd = np.r_[-2.0*np.ones(20)+rng.normal(size=20)*0.7, 2.0*np.ones(20)+rng.normal(size=20)*0.7]; yd = np.r_[np.zeros(20), np.ones(20)]
def train(loss, w0=-5.0, lr=1.0, T=400):
    w = w0; acc = []; 
    for t in range(T):
        p_ = sigm(w*xd); g = np.mean((p_-yd)*xd) if loss == 'ce' else np.mean(2*(p_-yd)*p_*(1-p_)*xd); w -= lr*g; acc.append(((sigm(w*xd) > 0.5) == yd).mean())
    return np.array(acc), w
a1, w1 = train('ce'); a2, w2 = train('mse'); print('final w ce, mse', w1, w2, 'acc after 400', a1[-1], a2[-1], 'first step acc>0.9 ce', np.argmax(a1 > 0.9), 'mse', np.argmax(a2 > 0.9) if (a2 > 0.9).any() else None)
fig, ax = plt.subplots(1, 2, figsize=(7.8, 3.1)); ax[0].plot(z, gce, 'k-', label='cross-entropy: $\\sigma(z)-1$'); ax[0].plot(z, gmse, 'r--', label='squared error: $(\\sigma-1)\\sigma(1-\\sigma)$'); ax[0].set_xlabel('logit $z$ (true label $y=1$)'); ax[0].set_ylabel('$\\partial\\mathrm{loss}/\\partial z$'); ax[0].legend(fontsize=7, loc='center left')
ax[1].plot(a1, 'k-', label='cross-entropy'); ax[1].plot(a2, 'r--', label='squared error'); ax[1].set_xscale('symlog', linthresh=1); ax[1].set_xlabel('gradient-descent step'); ax[1].set_ylabel('training accuracy'); ax[1].set_ylim(-0.05, 1.05); ax[1].legend(fontsize=7, loc='center right'); fig.tight_layout(); fs.save(fig, 'ch34_ce')
# worked CE numbers
pq = np.array([0.7, 0.2, 0.1]); pp = np.array([0.5, 0.3, 0.2]); H = -(pp*np.log2(pp)).sum(); CE = -(pp*np.log2(pq)).sum(); print('H, CE, KL bits', H, CE, CE-H)
# ---- InfoNCE and DV with optimal critic, correlated Gaussians
def sample(rho, n): x = rng.normal(size=n); y = rho*x+np.sqrt(1-rho**2)*rng.normal(size=n); return x, y
def crit(rho, x, y): return -0.5*np.log(1-rho**2)-(y-rho*x)**2/(2*(1-rho**2))+y**2/2
Ns = [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024]; fig, ax = plt.subplots(1, 2, figsize=(8.0, 3.2))
res = {}
for j, I in enumerate([1.0, 3.0, 6.0]):
    rho = np.sqrt(1-np.exp(-2*I)); out = []
    for N in Ns:
        vals = []
        for _ in range(max(20, 4000//N)):
            x, y = sample(rho, N); f = crit(rho, x[:, None], y[None, :]); lse = np.log(np.exp(f-f.max(1, keepdims=True)).sum(1))+f.max(1); vals.append(np.mean(np.diag(f)-lse+np.log(N)))
        out.append(np.mean(vals))
    res[I] = out; ax[0].semilogx(Ns, out, color='krb'[j], ls=LS[j], marker='o', ms=3, label=f'true $I={I:g}$ nats'); print('NCE I=', I, np.round(out, 3))
ax[0].semilogx(Ns, np.log(Ns), color='0.6', ls=':', label='$\\ln N$'); ax[0].set_xlabel('batch size $N$'); ax[0].set_ylabel('InfoNCE estimate (nats)'); ax[0].legend(fontsize=7, loc='upper left')
Is = np.array([0.5, 1, 2, 3, 4, 5, 6]); n = 1000; m_, s_ = [], []
for I in Is:
    rho = np.sqrt(1-np.exp(-2*I)); v = []
    for _ in range(200):
        x, y = sample(rho, n); f = crit(rho, x, y); yp = rng.permutation(y); fm = crit(rho, x, yp); v.append(f.mean()-np.log(np.mean(np.exp(fm))))
    m_.append(np.mean(v)); s_.append(np.std(v))
m_, s_ = np.array(m_), np.array(s_); print('DV mean', np.round(m_, 3), 'std', np.round(s_, 3))
ax[1].plot(Is, Is, 'k:', label='true $I$'); ax[1].errorbar(Is, m_, yerr=s_, color='r', ls='--', marker='o', ms=3, capsize=2, label='Donsker-Varadhan, $n=1000$'); ax[1].set_xlabel('true mutual information $I$ (nats)'); ax[1].set_ylabel('estimate (nats)'); ax[1].legend(fontsize=7, loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch34_nce')
# ---- information bottleneck, Gaussian
sy2 = 0.5; Ixy = 0.5*np.log(1+1/sy2)
def ib_pt(w, sT2):  # X=(X1,X2) iid N(0,1), T=w.X+N(0,sT2), Y=X1+N(0,sy2)
    w = np.asarray(w, float); IXT = 0.5*np.log(1+w@w/sT2); r2 = w[0]**2/((w@w+sT2)*(1+sy2)); return IXT, -0.5*np.log(1-r2)
sT = np.logspace(-2, 2.5, 200)
fa = np.array([ib_pt([1, 0], s) for s in sT]); fb = np.array([ib_pt([1/np.sqrt(2), 1/np.sqrt(2)], s) for s in sT]); fc = np.array([ib_pt([1, 1], s) for s in sT])
print('I(X;Y)', Ixy, 'rate at sT2=1 for A', ib_pt([1, 0], 1.0), 'B', ib_pt([1/np.sqrt(2), 1/np.sqrt(2)], 1.0))
# slope check of frontier: beta = dIXT/dIty
i0 = 100; sl = (fa[i0+1, 0]-fa[i0-1, 0])/(fa[i0+1, 1]-fa[i0-1, 1]); print('IB slope beta at sT2', sT[i0], sl)
fig, ax = plt.subplots(figsize=(4.8, 3.3)); ax.plot(fa[:, 0], fa[:, 1], 'k-', label='$T=X_1+$ noise (frontier)'); ax.plot(fb[:, 0], fb[:, 1], 'r--', label='$T=(X_1+X_2)/\\sqrt{2}+$ noise')
ax.axhline(Ixy, color='0.6', ls=':'); ax.text(0.02, Ixy+0.015, '$I(X;Y)$', fontsize=8); ax.set_xlim(0, 2.5); ax.set_ylim(-0.01, 0.62); ax.set_xlabel('compression cost $I(X;T)$ (nats)'); ax.set_ylabel('relevance $I(T;Y)$ (nats)'); ax.legend(fontsize=7, loc='lower right'); fig.tight_layout(); fs.save(fig, 'ch34_ib')
# ---- rate-distortion view of a linear-Gaussian VAE
al = rng.uniform(0, 1.5, 4000); sd = rng.uniform(0.02, 1.5, 4000); R = 0.5*(al**2+sd**2-1-np.log(sd**2)); D = 1-al**2/(al**2+sd**2)
print('min of D - exp(-2R) over random encoders', (D-np.exp(-2*R)).min(), 'frac with R<2', (R < 2).mean())
Rg = np.linspace(0.001, 3, 200); fig, ax = plt.subplots(figsize=(4.8, 3.3)); mk = R < 3
ax.plot(R[mk], D[mk], '.', color='0.7', ms=2, label='random encoders $(\\alpha,s)$'); ax.plot(Rg, np.exp(-2*Rg), 'k-', label='Shannon bound $D=\\mathrm{e}^{-2R}$')
bt = np.array([0.02, 0.05, 0.1, 0.25, 0.5, 1.0]); sb = np.minimum(bt, 1.0); Rb = -0.5*np.log(sb); Db = sb; ax.plot(Rb, Db, 'r*', ms=8, label='optimal encoders for $\\beta=0.02\\ldots1$ ($\\sigma_d^2=1$)')
print('beta points R, D', np.round(Rb, 3), np.round(Db, 3), 'check exp(-2R)', np.round(np.exp(-2*Rb), 3))
ax.set_xlabel('rate $R=\\langle D_{\\mathrm{KL}}(q\\|p)\\rangle$ (nats)'); ax.set_ylabel('distortion $D$ (MSE)'); ax.set_ylim(0, 1.5); ax.legend(fontsize=7, loc='upper right'); fig.tight_layout(); fs.save(fig, 'ch34_rd')
# ---- MDL polynomial degree, and compression = prediction
nn = 60; xs = np.linspace(-1, 1, nn); ytrue = lambda x: 1+0.5*x-1.5*x**3; yy = ytrue(xs)+0.15*rng.normal(size=nn); xt = rng.uniform(-1, 1, 400); yt = ytrue(xt)+0.15*rng.normal(size=400)
ks = np.arange(0, 11); rss, tst, mdl = [], [], []
for k in ks:
    c = np.polyfit(xs, yy, k); r = np.sum((np.polyval(c, xs)-yy)**2); rss.append(r/nn); tst.append(np.mean((np.polyval(c, xt)-yt)**2)); mdl.append(0.5*nn*np.log2(r/nn)+0.5*(k+1)*np.log2(nn))
mdl = np.array(mdl); print('MDL argmin', ks[mdl.argmin()], 'train mse', np.round(rss, 4), 'test', np.round(tst, 4))
fn = os.path.join(sys.prefix, 'LICENSE.txt'); txt = open(fn, 'rb').read().decode('latin1'); txt = txt[:60000]; print('text length', len(txt), 'distinct chars', len(set(txt)))
def prequential(s, k):
    """Witten-Bell interpolated order-k character model, code length = sum of -log2 p (adaptive, decodable)."""
    cnt = defaultdict(lambda: defaultdict(float)); tot = defaultdict(float); bits = 0.0
    for i, ch in enumerate(s):
        p = 1/128
        for j in range(0, k+1):
            ctx = s[i-j:i] if (j and i >= j) else ('' if j == 0 else None)
            if ctx is None: break
            n = tot[ctx]; u = len(cnt[ctx])
            p = (cnt[ctx].get(ch, 0.0)+u*p)/(n+u) if n > 0 else p
        bits += -np.log2(p)
        for j in range(0, k+1):
            ctx = s[i-j:i] if (j and i >= j) else ('' if j == 0 else None)
            if ctx is None: break
            cnt[ctx][ch] += 1; tot[ctx] += 1
    return bits/len(s)
orders = [0, 1, 2, 3, 4, 5, 6]; bpc = [prequential(txt, k) for k in orders]; raw = txt.encode('latin1'); L = len(raw)
tools = {'zlib': 8*len(zlib.compress(raw, 9))/L, 'bz2': 8*len(bz2.compress(raw, 9))/L, 'lzma': 8*len(lzma.compress(raw))/L}; print('bits/char by order', np.round(bpc, 3), 'tools', tools)
fig, ax = plt.subplots(1, 2, figsize=(8.0, 3.2)); ax[0].plot(ks, 0.5*nn*np.log2(np.array(rss)), 'k-o', ms=3, label='data cost $(n/2)\\log_2(\\mathrm{RSS}/n)$'); ax[0].plot(ks, mdl, 'r--s', ms=3, label='total two-part length')
ax[0].set_xlabel('polynomial degree $k$'); ax[0].set_ylabel('description length (bits)'); ax[0].legend(fontsize=7, loc='upper right')
ax[1].plot(orders, bpc, 'k-o', ms=3, label='adaptive order-$k$ model')
for i, (nm, v) in enumerate(tools.items()): ax[1].axhline(v, color='rbm'[i], ls=LS[i+1], label=nm)
ax[1].set_xlabel('context length $k$ (characters)'); ax[1].set_ylabel('code length (bits per character)'); ax[1].legend(fontsize=7); fig.tight_layout(); fs.save(fig, 'ch34_mdl')
