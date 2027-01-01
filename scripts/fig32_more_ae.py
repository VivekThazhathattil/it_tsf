"""ch32 more: linear autoencoder = POD, and why POD needs many modes for a translating pulse."""
from figstyle import *
rng = np.random.default_rng(7)
m, n = 128, 400; x = np.linspace(0, 1, m, endpoint=False); w = 0.04
def pulse(c): d = (x-c+0.5) % 1-0.5; return np.exp(-d**2/(2*w**2))
X = np.stack([pulse(c) for c in rng.uniform(0, 1, n)], axis=1)   # translating Gaussian pulse, random positions
U, S, Vh = np.linalg.svd(X, full_matrices=False); E = S**2/np.sum(S**2)
err_pod = lambda r: np.linalg.norm(X-U[:, :r]@(U[:, :r].T@X))/np.linalg.norm(X)
rs = np.arange(1, 41); ep = np.array([err_pod(r) for r in rs]); print('POD rel. error r=1,2,3,5,10,20,30:', ep[[0, 1, 2, 4, 9, 19, 29]]); print('modes for 99% energy', np.searchsorted(np.cumsum(E), 0.99)+1, ' 99.9%:', np.searchsorted(np.cumsum(E), 0.999)+1)
# linear autoencoder with r latent variables trained by Adam on the same data
def train_lin_ae(r, iters=20000, lr=3e-3):
    We = 0.1*rng.standard_normal((r, m)); Wd = 0.1*rng.standard_normal((m, r)); p = [We, Wd]; mo = [np.zeros_like(a) for a in p]; v = [np.zeros_like(a) for a in p]
    for it in range(1, iters+1):
        Z = We@X; R = Wd@Z-X; gD = 2*R@Z.T/X.size; gE = 2*Wd.T@R@X.T/X.size
        for i, (pp, g) in enumerate(zip(p, [gE, gD])):
            mo[i] = 0.9*mo[i]+0.1*g; v[i] = 0.999*v[i]+0.001*g*g; pp -= lr*(mo[i]/(1-0.9**it))/(np.sqrt(v[i]/(1-0.999**it))+1e-12)
    return We, Wd
rr = [2, 4, 8]; res = []
for r in rr:
    We, Wd = train_lin_ae(r); e_ae = np.linalg.norm(X-Wd@We@X)/np.linalg.norm(X)
    Q, _ = np.linalg.qr(Wd); ang = np.degrees(np.arccos(np.clip(np.linalg.svd(U[:, :r].T@Q, compute_uv=False), -1, 1)))
    res.append(e_ae); print('r', r, 'AE error', e_ae, 'POD error', err_pod(r), 'max principal angle (deg)', ang.max())
# nonlinear one-parameter parametrisation: encode position c by the location of the maximum, decoder = pulse(c)
c_est = (np.angle(np.exp(2j*np.pi*x)@X)/(2*np.pi)) % 1;  # circular centre of mass
Xr = np.stack([pulse(c) for c in c_est], axis=1); print('1-parameter shift-decoder error', np.linalg.norm(X-Xr)/np.linalg.norm(X))
fig, ax = plt.subplots(1, 3, figsize=(8.4, 2.9))
ax[0].plot(x, X[:, 0], 'k-', label='snapshot 1'); ax[0].plot(x, X[:, 1], 'r--', label='snapshot 2'); ax[0].plot(x, X[:, 2], 'b-.', label='snapshot 3'); ax[0].set_xlabel(r'$x/L$'); ax[0].set_ylabel('$u$'); ax[0].legend(fontsize=7)
ax[1].semilogy(rs, ep, 'k-o', ms=3, label='POD'); ax[1].semilogy(rr, res, 'rs', ms=6, mfc='none', label='linear autoencoder'); ax[1].axhline(max(np.linalg.norm(X-Xr)/np.linalg.norm(X), 1e-4), color='b', ls='-.', lw=0.9, label='1 nonlinear parameter')
ax[1].set_xlabel('modes or latent variables $r$'); ax[1].set_ylabel('relative reconstruction error'); ax[1].legend(fontsize=7)
for j, c, ls in [(0, 'k', '-'), (1, 'r', '--'), (2, 'b', '-.'), (7, 'm', ':')]: ax[2].plot(x, U[:, j], c+ls, label='mode %d' % (j+1))
ax[2].set_xlabel(r'$x/L$'); ax[2].set_ylabel('POD mode'); ax[2].set_ylim(-0.32, 0.17); ax[2].legend(fontsize=7, loc='lower center', ncol=2)
fig.tight_layout(); save(fig, 'ch32_more_ae', params=dict(m=m, n=n, width=w, seed=7, optimiser='Adam 20000 it'))
