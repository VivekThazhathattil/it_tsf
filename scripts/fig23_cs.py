"""Compressed sensing: sparse recovery from random point samples (DCT-sparse signal) and the success phase transition."""
from fig23_common import *
from scipy.fft import idct, dct
rng = np.random.default_rng(4); n = 256
Psi = idct(np.eye(n), norm='ortho', axis=0)     # columns = DCT basis vectors
def omp(A, y, K):
    r = y.copy(); S = []
    for _ in range(K):
        S.append(int(np.argmax(np.abs(A.T@r)))); c, *_ = np.linalg.lstsq(A[:, S], y, rcond=None); r = y-A[:, S]@c
    z = np.zeros(A.shape[1]); z[S] = c; return z
def trial(K, M, rnd=True):
    s = np.zeros(n); idx = rng.choice(n, K, replace=False); s[idx] = rng.normal(size=K)
    x = Psi@s; rows = rng.choice(n, M, replace=False); A = Psi[rows]
    z = omp(A, x[rows], K); return np.linalg.norm(Psi@z-x)/np.linalg.norm(x) < 1e-6, x, rows, Psi@z
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ok, x, rows, xr = trial(8, 48)
while not ok: ok, x, rows, xr = trial(8, 48)
ax[0].plot(x, 'k-', label='true signal ($K=8$ DCT modes)'); ax[0].plot(rows, x[rows], 'bo', ms=3, label='48 random samples (19%)'); ax[0].plot(xr, 'r--', label='$\\ell_0$/OMP reconstruction')
ax[0].set_xlabel('grid point $j$'); ax[0].set_ylabel('signal'); ax[0].legend(fontsize=6.5, loc='lower right')
Ms = np.arange(8, 121, 4)
for K, c, ls in zip([4, 8, 16], 'kbr', fs.LS):
    P = [np.mean([trial(K, M)[0] for _ in range(100)]) for M in Ms]; ax[1].plot(Ms, P, color=c, ls=ls, marker='o', ms=2.5, label='$K=%d$' % K)
    print(K, 'M for 50%:', Ms[np.argmax(np.array(P) >= 0.5)], 'K log(N/K)=', K*np.log(n/K))
ax[1].set_xlabel('number of samples $M$ ($N=256$)'); ax[1].set_ylabel('probability of exact recovery'); ax[1].legend(fontsize=8)
fs.save(fig, 'ch23_cs', params=dict(N=n))
