"""PPO clipped surrogate: objective shape and drift of the policy under repeated epochs on one batch (ml7, ch34)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import figstyle as fs
import matplotlib.pyplot as plt
mu = np.array([1., 2., 3.]); eps = 0.2
def softmax(z): e = np.exp(z-z.max()); return e/e.sum()
def run(clip, epochs=60, lr=0.5, N=64, seed=0):
    r_ = np.random.default_rng(seed); th = np.zeros(3); pold = softmax(th)
    a = r_.choice(3, N, p=pold); R = mu[a]+r_.normal(0, 1, N); A = R-R.mean(); kl = []; mx = []
    for e in range(epochs):
        p = softmax(th); ratio = p[a]/pold[a]
        act = np.ones(N, bool) if not clip else ~(((A > 0) & (ratio > 1+eps)) | ((A < 0) & (ratio < 1-eps)))
        g = np.zeros(3)
        for i in np.where(act)[0]:
            dl = -p.copy(); dl[a[i]] += 1; g += ratio[i]*A[i]*dl
        th = th+lr*g/N; pn = softmax(th); kl.append((pold*np.log(pold/pn)).sum()); mx.append(np.max(pn[a]/pold[a]))
    return np.array(kl), np.array(mx)
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.2)); r = np.linspace(0, 2.2, 400)
for i, (A, lab) in enumerate([(1, '$A>0$'), (-1, '$A<0$')]):
    ax[0].plot(r, np.minimum(r*A, np.clip(r, 1-eps, 1+eps)*A), color='kr'[i], ls=fs.LS[i], label=lab+' clipped')
    ax[0].plot(r, r*A, color='kr'[i], ls=':', lw=0.8)
ax[0].axvline(1, color='gray', lw=0.5); ax[0].set_xlabel('ratio $\\rho=\\pi_\\theta/\\pi_{old}$'); ax[0].set_ylabel('objective per sample ($|A|=1$)'); ax[0].legend(loc='lower left')
res = {c: [run(c, seed=s) for s in range(20)] for c in (True, False)}
for i, c in enumerate((True, False)):
    kl = np.mean([x[0] for x in res[c]], 0); mx = np.mean([x[1] for x in res[c]], 0); lab = 'clipped' if c else 'unclipped'
    ax[1].plot(np.arange(1, 61), kl, color='kr'[i], ls=fs.LS[i], label=lab); ax[2].plot(np.arange(1, 61), mx, color='kr'[i], ls=fs.LS[i], label=lab)
    print(lab, 'KL at epoch 1,5,20,60:', kl[[0, 4, 19, 59]].round(4), 'max ratio of sampled actions', mx[[0, 4, 19, 59]].round(2))
ax[1].set_yscale('log'); ax[1].set_xlabel('epoch on the same batch'); ax[1].set_ylabel('KL$(\\pi_{old}\\|\\pi_\\theta)$'); ax[1].legend()
ax[2].set_xlabel('epoch on the same batch'); ax[2].set_ylabel('largest ratio $\\rho$ in the batch'); ax[2].axhline(1+eps, color='b', ls=':'); ax[2].legend()
fig.subplots_adjust(wspace=0.4)
fs.save(fig, 'ch34_ml_ppo', params=dict(eps=eps, lr=0.5, N=64, seeds=20))
