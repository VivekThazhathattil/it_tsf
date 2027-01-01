"""lec2: stationary non-reversible 3-state chain; forward vs backward conditional laws, equal entropies."""
import itertools, numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
q = 0.1
P = np.array([[q, 1-q, 0], [0, q, 1-q], [1-q, 0, q]]); pi = np.ones(3)/3
h = lambda p: -sum(x*np.log2(x) for x in p if x > 0)
def joint(n):
    J = {}
    for s in itertools.product(range(3), repeat=n+1):
        p = pi[s[0]]
        for a, b in zip(s[:-1], s[1:]): p *= P[a, b]
        J[s] = p
    return J
def H(J, idx):
    m = {}
    for s, p in J.items():
        k = tuple(s[i] for i in idx); m[k] = m.get(k, 0)+p
    return h(m.values())
res = []
for n in range(1, 5):
    J = joint(n)  # (X_{-n},...,X_0) has the same law as (X_0..X_n) by stationarity; backward = reverse tuple order
    past = H(J, range(n+1)) - H(J, range(n))                 # H(X0|X_-1..X_-n) : last coordinate given the first n
    fut = H(J, range(n+1)) - H(J, range(1, n+1))            # H(X0|X_1..X_n): first coordinate given the last n
    res.append((n, past, fut)); print(n, round(past, 6), round(fut, 6))
print('h(0.1)=', h([q, 1-q]))
fwd = P[0]; bwd = P[:, 0]/P[:, 0].sum()
print('forward law of X1 given X0=0:', fwd, ' backward law of X0 given X1=0:', bwd)
rng = np.random.default_rng(3); T = 36; x = np.zeros(T, int); x[0] = rng.integers(3)
for t in range(1, T): x[t] = rng.choice(3, p=P[x[t-1]])
fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.6), sharey=True)
ax[0].plot(range(T), x, 'ko-', ms=3, lw=0.8); ax[1].plot(range(T), x[::-1], 'rs--', ms=3, lw=0.8)
for a, l in zip(ax, ['(a)', '(b)']): a.set_xlabel('$t$'); a.set_yticks([0, 1, 2]); a.set_ylim(-0.3, 2.3); a.text(0.0, 1.03, l, transform=a.transAxes)
ax[0].set_ylabel('state $X_t$')
fs.save(fig, 'ch08_lec_arrow', params=dict(q=q, T=T, seed=3), source_data=['simulated chain'])
