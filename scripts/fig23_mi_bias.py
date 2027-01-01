"""Finite-sample bias of plug-in (histogram) and KSG mutual-information estimators."""
from fig23_common import *
from scipy.spatial import cKDTree
from scipy.special import digamma
rng = np.random.default_rng(2)
def mi_hist(x, y, B):
    h, _, _ = np.histogram2d(x, y, B); p = h/h.sum(); px = p.sum(1, keepdims=True); py = p.sum(0, keepdims=True); m = p > 0
    return (p[m]*np.log(p[m]/(px@py)[m])).sum()
def ksg(x, y, k=4):
    z = np.c_[x, y]; t = cKDTree(z); d, _ = t.query(z, k+1, p=np.inf); e = d[:, -1]-1e-12
    tx = cKDTree(x[:, None]); ty = cKDTree(y[:, None])
    nx = np.array([len(tx.query_ball_point([xi], r, p=np.inf))-1 for xi, r in zip(x, e)]); ny = np.array([len(ty.query_ball_point([yi], r, p=np.inf))-1 for yi, r in zip(y, e)])
    return digamma(k)+digamma(len(x))-np.mean(digamma(nx+1)+digamma(ny+1))
Ns = np.array([300, 1000, 3000, 10000, 30000]); fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for B, c, ls in zip([8, 16, 32], 'krb', fs.LS):
    est = [np.mean([mi_hist(rng.normal(size=N), rng.normal(size=N), B) for _ in range(10)])/np.log(2) for N in Ns]
    ax[0].loglog(Ns, est, color=c, ls=ls, marker='o', ms=3, label='$B=%d$ bins' % B); ax[0].loglog(Ns, (B-1)**2/(2*Ns*np.log(2)), color=c, ls=':', lw=0.8)
    print(B, np.round(est, 4), np.round((B-1)**2/(2*Ns*np.log(2)), 4))
ax[0].set_xlabel('samples $N$'); ax[0].set_ylabel('estimated $I$ for independent data (bit)'); ax[0].legend(fontsize=7)
rho = 0.9; Itrue = -0.5*np.log2(1-rho**2); Ns2 = np.array([200, 500, 1000, 3000, 10000]); eh = []; ek = []
for N in Ns2:
    a = []; b = []
    for _ in range(5):
        x = rng.normal(size=N); y = rho*x+np.sqrt(1-rho**2)*rng.normal(size=N); a.append(mi_hist(x, y, 16)/np.log(2)); b.append(ksg(x, y)/np.log(2))
    eh.append(np.mean(a)); ek.append(np.mean(b))
ax[1].semilogx(Ns2, eh, 'ko-', ms=3, label='histogram, $B=16$'); ax[1].semilogx(Ns2, ek, 'rs--', ms=3, label='KSG ($k=4$)'); ax[1].axhline(Itrue, color='b', ls=':', label='exact %.3f bit' % Itrue)
ax[1].set_xlabel('samples $N$'); ax[1].set_ylabel(r'estimated $I$, Gaussian $\rho=0.9$ (bit)'); ax[1].legend(fontsize=7)
print('true', Itrue, np.round(eh, 3), np.round(ek, 3))
fs.save(fig, 'ch23_mi_bias', params=dict(rho=rho))
