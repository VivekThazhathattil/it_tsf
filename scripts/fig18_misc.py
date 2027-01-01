"""Binary multiplier two-way channel (Shannon bounds), cognitive-radio DPC scheme, and DoF vs number of users."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
h = lambda p: np.where((p > 0) & (p < 1), -p*np.log2(np.clip(p, 1e-300, 1))-(1-p)*np.log2(np.clip(1-p, 1e-300, 1)), 0.0)
fig, a0 = plt.subplots(figsize=(4.4, 3.4)); ax = [a0, None, None]
# two-way: Y=X1*X2 seen by both. inner: independent Bernoulli(p1),Bernoulli(p2): R1=p2 h(p1), R2=p1 h(p2)
p = np.linspace(0, 1, 201); P1, P2 = np.meshgrid(p, p); R1 = P2*h(P1); R2 = P1*h(P2)
# outer: general joint pmf (q11 = P(1,1), q10, q01); R1=I(X1;Y|X2)=P(X2=1)*h(P(X1=1|X2=1)) etc
rng = np.random.default_rng(0); q = rng.dirichlet([1, 1, 1, 1], 400000)
q00, q01, q10, q11 = q.T
o1 = (q01+q11)*h(q11/np.maximum(q01+q11, 1e-12)); o2 = (q10+q11)*h(q11/np.maximum(q10+q11, 1e-12))
def hull(x, y, n=240):
    bins = np.linspace(0, 1, n); idx = np.digitize(x, bins); out = np.full(n+1, 0.0)
    np.maximum.at(out, idx, y); out = np.maximum.accumulate(out[::-1])[::-1]; return bins, out[1:n+1]
bi, yi = hull(R1.ravel(), R2.ravel()); bo, yo = hull(o1, o2)
ax[0].plot(bo, yo, 'r--', label='Shannon outer bound'); ax[0].plot(bi, yi, 'k-', label='Shannon inner bound')
ax[0].set_xlabel('$R_1$ (bits/use)'); ax[0].set_ylabel('$R_2$ (bits/use)'); ax[0].legend(); ax[0].set_xlim(0, 1); ax[0].set_ylim(0, 1)
si = np.max(np.minimum(R1, R2)); so = np.max(np.minimum(o1, o2)); print('sym inner', si, 'sym outer', so)
fs.save(fig, 'ch18_twoway', params=dict(inner='independent Bernoulli', outer='Shannon joint pmf'))
fig, a1 = plt.subplots(figsize=(4.8, 3.4)); ax[1] = a1
# cognitive: S=I=10 (equal), beta power fraction
S1 = S2 = 10.0; I = 10.0; C = lambda s: 0.5*np.log2(1+s)
be = np.linspace(0, 1, 201)
R2c = C((1-be)*S2); R1c = C((np.sqrt(S1)+np.sqrt(be*I))**2/(1+(1-be)*I))
ax[1].plot(R1c, R2c, 'k-', label='cognitive (DPC + coherent help)')
# TIN w/ power split time-sharing: non-cognitive treat-as-noise point, TDMA line
t = C(S1/(1+I)); ax[1].plot([t], [t], 'rs', label='non-cognitive, treat as noise')
ax[1].plot([0, C(S1)], [C(S2), 0], 'b-.', label='time sharing (TDMA)')
ax[1].set_xlabel('$R_1$ (bits/use)'); ax[1].set_ylabel('$R_2$ (bits/use)'); ax[1].legend(fontsize=7, loc='upper right'); ax[1].set_xlim(0, 2.2); ax[1].set_ylim(0, 2.0)
print('cog beta=0', R1c[0], R2c[0], 'beta=.25', R1c[50], R2c[50], 'beta=1', R1c[-1], R2c[-1], 'tin', t, 'C(S)', C(10))
fs.save(fig, 'ch18_cognitive', params=dict(S=10, I=10))
fig, a2 = plt.subplots(figsize=(4.4, 3.2)); ax[2] = a2
K = np.arange(2, 21)
ax[2].plot(K, K/2, 'k-o', ms=3, label='interference alignment $K/2$'); ax[2].plot(K, np.ones_like(K), 'r--s', ms=3, label='orthogonal (TDMA/FDMA) $1$')
ax[2].set_xticks([2,4,6,8,10,12,14,16,18,20]); ax[2].set_xlabel('number of user pairs $K$'); ax[2].set_ylabel('sum DoF'); ax[2].legend(loc='upper left')
fs.save(fig, 'ch18_dof', params=dict(K='2..20'))
