"""ch32 more: sparse sensor placement for POD-based reconstruction: random versus QR-pivoted sensors."""
from figstyle import *
import scipy.linalg as sl
rng = np.random.default_rng(12)
m, n, r = 200, 800, 8; x = np.linspace(-1, 1, m)
# random smooth non-periodic fields: Legendre-type expansion with decaying coefficients
from numpy.polynomial import legendre as Lg
V = np.stack([Lg.legval(x, np.eye(30)[j]) for j in range(30)], axis=1)
def snaps(nn): a = rng.standard_normal((30, nn))*(np.arange(30)[:, None]+1.0)**(-1.5); return V@a
X = snaps(n); Xt = snaps(300); U, S, _ = np.linalg.svd(X, full_matrices=False); Psi = U[:, :r]
print('POD energy captured by r=8:', np.sum(S[:r]**2)/np.sum(S**2))
_, _, piv = sl.qr(Psi.T, pivoting=True); qr_idx = piv[:r]; print('QR sensor positions x:', np.sort(x[qr_idx]))
def recon_err(idx, noise=0.01, nt=300):
    A = Psi[idx]; Y = Xt[idx]+noise*np.std(X)*rng.standard_normal((len(idx), nt)); a = np.linalg.lstsq(A, Y, rcond=None)[0]; Xr = Psi@a
    return np.linalg.norm(Xt-Xr)/np.linalg.norm(Xt), np.linalg.cond(A)
e_qr, c_qr = recon_err(qr_idx); print('QR: error', e_qr, 'cond', c_qr)
rand = [recon_err(rng.choice(m, r, replace=False)) for _ in range(500)]; er = np.array([a for a, b in rand]); cr = np.array([b for a, b in rand])
print('random r sensors: median error', np.median(er), '90th pct', np.percentile(er, 90), 'median cond', np.median(cr), 'max cond', cr.max())
rand2 = [recon_err(rng.choice(m, 2*r, replace=False)) for _ in range(500)]; e2 = np.array([a for a, b in rand2]); c2 = np.array([b for a, b in rand2]); print('random 2r sensors: median error', np.median(e2), '90th', np.percentile(e2, 90), 'median cond', np.median(c2))
print('truncation error floor (no sensor noise, full projection):', np.linalg.norm(Xt-Psi@(Psi.T@Xt))/np.linalg.norm(Xt))
fig, ax = plt.subplots(1, 3, figsize=(8.4, 2.9))
for j, c, ls in [(0, 'k', '-'), (1, 'r', '--'), (2, 'b', '-.'), (3, 'm', ':')]: ax[0].plot(x, Psi[:, j], c+ls, label='mode %d' % (j+1))
ax[0].plot(x[qr_idx], np.zeros(r), 'g^', ms=6, label='QR sensors'); ax[0].set_xlabel(r'$x/h$'); ax[0].set_ylabel('POD mode'); ax[0].set_ylim(-0.3, 0.2); ax[0].legend(fontsize=6, ncol=3, loc='lower center')
ax[1].hist(np.log10(er), bins=30, color='0.8', edgecolor='0.4', label=r'random, $p=r$'); ax[1].hist(np.log10(e2), bins=30, color='c', alpha=0.5, label=r'random, $p=2r$'); ax[1].axvline(np.log10(e_qr), color='r', ls='--', label=r'QR pivoting, $p=r$')
ax[1].set_xlabel(r'$\log_{10}$ relative reconstruction error'); ax[1].set_ylabel('number of trials'); ax[1].set_ylim(0, 1.5*ax[1].get_ylim()[1]); ax[1].legend(fontsize=7)
ax[2].semilogy(np.arange(1, 501), np.sort(cr), 'k-', label=r'random, $p=r$'); ax[2].axhline(c_qr, color='r', ls='--', label='QR pivoting'); ax[2].set_xlabel('trial (sorted)'); ax[2].set_ylabel(r'condition number of $\Psi_S$'); ax[2].legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch32_more_sensors', params=dict(m=m, n=n, r=r, noise=0.01, seed=12, trials=500))
