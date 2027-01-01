from figstyle import *
from scipy.stats import binom
th0, th1 = 0.3, 0.6
l1, l0 = np.log2(th1/th0), np.log2((1-th1)/(1-th0))
D01 = th0*np.log2(th0/th1)+(1-th0)*np.log2((1-th0)/(1-th1))
D10 = th1*np.log2(th1/th0)+(1-th1)*np.log2((1-th1)/(1-th0))
lam = np.linspace(0, 1, 20001)
Z = (th0**(1-lam)*th1**lam + (1-th0)**(1-lam)*(1-th1)**lam)
C = -np.log2(Z.min())
rng = np.random.default_rng(1)
def llr_steps(th, size):
    x = rng.random(size) < th
    return np.where(x, l1, l0)
def run(th, b, nrun):
    T = np.zeros(nrun); S = np.zeros(nrun); act = np.ones(nrun, bool); s = np.zeros(nrun); t = 0
    while act.any():
        t += 1; s[act] += llr_steps(th, act.sum()); T[act] = t
        act &= np.abs(s) < b
    return T, s
def nfixed(eps):
    n = 1
    while True:
        k = np.arange(n+1); thr = k*l1+(n-k)*l0
        a = binom.pmf(k, n, th0)[thr >= 0].sum(); b = binom.pmf(k, n, th1)[thr < 0].sum()
        if max(a, b) <= eps: return n
        n += 1
# sample paths
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.1))
b = np.log2(1e3)
for j in range(6):
    s = [0]
    while abs(s[-1]) < b: s.append(s[-1]+llr_steps(th0, 1)[0])
    ax[0].step(range(len(s)), s, where='post', lw=0.9, color='k' if j else 'r')
for sgn in (1, -1): ax[0].axhline(sgn*b, color='b', ls='--')
ax[0].text(1, b+0.4, r'decide $H_1$', color='b', fontsize=8); ax[0].text(1, -b-1.3, r'decide $H_0$', color='b', fontsize=8)
ax[0].set_xlabel(r'sample number $n$'); ax[0].set_ylabel(r'$S_n=\sum_{k=1}^{n}\log_2\frac{P_1(X_k)}{P_0(X_k)}$ (bits)'); ax[0].set_ylim(-b-3, b+3)
ax[0].set_xlim(0, 40); ax[0].set_yticks([-10, -5, 0, 5, 10]); ax[0].set_xticks([0, 10, 20, 30, 40])
ax[0].axhline(0, color='0.7', lw=0.5)
L = np.arange(2, 21, 3.0)
E0, E1, NF = [], [], []
for lb in L:
    bb = lb
    E0.append(run(th0, bb, 4000)[0].mean()); E1.append(run(th1, bb, 4000)[0].mean()); NF.append(nfixed(2.0**-lb))
ax[1].plot(L, E0, 'ko', ms=4, label=r'SPRT, $\mathbb{E}_0[T]$ (simulation)'); ax[1].plot(L, E1, 'ks', mfc='none', ms=4, label=r'SPRT, $\mathbb{E}_1[T]$ (simulation)')
ax[1].plot(L, L/D01, 'r-', label=r'$\log(1/\varepsilon)/D(P_0\|P_1)$'); ax[1].plot(L, L/D10, 'r--', label=r'$\log(1/\varepsilon)/D(P_1\|P_0)$')
ax[1].plot(L, NF, 'b-.', label=r'fixed $n$ (balanced LRT)'); ax[1].plot(L, L/C, 'c:', label=r'$\log(1/\varepsilon)/C(P_0,P_1)$')
ax[1].set_xlabel(r'$\log_2(1/\varepsilon)$'); ax[1].set_ylabel(r'samples needed'); ax[1].set_xlim(2, 20); ax[1].set_ylim(0, 300)
ax[1].set_xticks([2, 6, 10, 14, 18, 20]) if False else ax[1].set_xticks([2, 5, 8, 11, 14, 17, 20]); ax[1].legend(fontsize=7, loc='upper left')
fig.tight_layout(); save(fig, 'ch03_sprt', params=dict(th0=th0, th1=th1, D01=D01, D10=D10, C=C, runs=4000))
print(D01, D10, C, list(zip(L, E0, NF)))
