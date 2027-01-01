from figstyle import *
th0, th1 = .3, .6
l1, l0 = np.log2(th1/th0), np.log2((1-th1)/(1-th0))
D01 = th0*np.log2(th0/th1)+(1-th0)*np.log2((1-th0)/(1-th1)); D10 = th1*np.log2(th1/th0)+(1-th1)*np.log2((1-th1)/(1-th0))
rng = np.random.default_rng(3); b = np.log2(1e3)
def path(th):
    s = [0.]
    while abs(s[-1]) < b: s.append(s[-1]+(l1 if rng.random() < th else l0))
    return np.array(s)
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.1))
n = np.arange(0, 60)
for j in range(4): p = path(th0); ax[0].step(range(len(p)), p, where='post', color='k', lw=.8)
for j in range(4): p = path(th1); ax[0].step(range(len(p)), p, where='post', color='r', lw=.8, ls='--')
ax[0].plot(n, -D01*n, 'b-', lw=1.8); ax[0].plot(n, D10*n, 'b--', lw=1.8)
for s in (1, -1): ax[0].axhline(s*b, color='g', ls=':')
ax[0].set_xlim(0, 60); ax[0].set_ylim(-b-3, b+3); ax[0].set_xlabel('sample number $n$'); ax[0].set_ylabel(r'$S_n$ (bits)')
ax[0].text(1, b+.5, r'decide $H_1$', fontsize=8); ax[0].text(1, -b-1.8, r'decide $H_0$', fontsize=8)
T = []
for _ in range(20000): T.append(len(path(th0))-1)
T = np.array(T); print(T.mean(), (b)/D01, (np.log2(1e3)+0)/D01)
ax[1].hist(T, bins=np.arange(0, 100, 2), color='0.8', edgecolor='k', density=True)
ax[1].axvline(T.mean(), color='r', ls='-'); ax[1].axvline(b/D01, color='b', ls='--')
ax[1].set_xlabel(r'stopping time $T$ under $H_0$'); ax[1].set_ylabel('probability density')
fig.tight_layout(); save(fig, 'ch03_wald_walk', params=dict(eps=1e-3, runs=20000, mean_T=float(T.mean())))
