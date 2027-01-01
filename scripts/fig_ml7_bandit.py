"""Regret of exploration strategies on a 10-armed Gaussian bandit (ml7, ch34)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import figstyle as fs
import matplotlib.pyplot as plt
K, T, R = 10, 5000, 400; rng = np.random.default_rng(7)
mu = rng.normal(0, 1, (R, K)); best = mu.max(1); ar = np.arange(R)
def run(kind, par=None):
    N = np.zeros((R, K)); S = np.zeros((R, K)); reg = np.zeros(T); Q = np.zeros((R, K)); S2 = np.zeros((R, K))
    for t in range(T):
        if kind == 'greedy': a = Q.argmax(1)
        elif kind == 'eps':
            e = par if par is not None else min(1, 5/(t+1)); a = np.where(rng.random(R) < e, rng.integers(0, K, R), Q.argmax(1))
        elif kind == 'ucb':
            bonus = np.sqrt(2*np.log(t+1)/np.maximum(N, 1)); sc = np.where(N == 0, np.inf, Q+bonus); a = sc.argmax(1)
        elif kind == 'soft':
            z = np.exp((Q-Q.max(1, keepdims=True))/par); p = z/z.sum(1, keepdims=True)
            a = (p.cumsum(1) > rng.random((R, 1))).argmax(1)
        elif kind == 'ts':
            m = np.where(N > 0, S/np.maximum(N, 1), 0); sd = 1/np.sqrt(N+1); a = (rng.normal(m*N/(N+1), sd)).argmax(1)
        r = mu[ar, a]+rng.normal(0, 1, R)
        N[ar, a] += 1; S[ar, a] += r
        Q[ar, a] = S[ar, a]/N[ar, a]
        reg[t] = (best-mu[ar, a]).mean()
    return np.cumsum(reg)
runs = [('greedy', None, 'greedy'), ('eps', 0.1, r'$\epsilon=0.1$'), ('eps', None, r'$\epsilon_t=\min(1,5/t)$'), ('soft', 0.2, r'softmax $\tau=0.2$'), ('ucb', None, 'UCB1'), ('ts', None, 'Thompson')]
fig, ax = plt.subplots(); res = {}
for i, (k, p, lab) in enumerate(runs):
    c = run(k, p); res[lab] = c; ax.plot(np.arange(1, T+1), c, color='krbcmg'[i], ls=fs.LS[i], label=lab)
    print(lab, 'regret at t=100,1000,5000:', c[99].round(1), c[999].round(1), c[-1].round(1))
ax.set_xlabel('step $t$'); ax.set_ylabel('mean cumulative regret'); ax.legend(loc='upper left')
fs.save(fig, 'ch34_ml_bandit', params=dict(K=K, T=T, runs=R, seed=7))
