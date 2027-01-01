"""ch32 more: POD versus DMD on two travelling waves (one weakly damped) plus noise."""
from figstyle import *
rng = np.random.default_rng(6)
m, n, dt = 64, 300, 0.05; x = np.linspace(0, 2*np.pi, m, endpoint=False); t = np.arange(n)*dt
w1, s1, k1, a1 = 2.0, -0.05, 2, 1.0     # wave 1: cos(k1 x - w1 t) with decay rate s1
w2, s2, k2, a2 = 7.0, 0.0, 5, 0.3
X0 = a1*np.exp(s1*t)[None, :]*np.cos(k1*x[:, None]-w1*t[None, :])+a2*np.exp(s2*t)[None, :]*np.cos(k2*x[:, None]-w2*t[None, :])
def dmd(X, r):
    U, S, Vh = np.linalg.svd(X[:, :-1], full_matrices=False); U, S, Vh = U[:, :r], S[:r], Vh[:r]
    At = U.conj().T@X[:, 1:]@Vh.conj().T/S; ev = np.linalg.eigvals(At); return np.log(ev.astype(complex))/dt
fig, ax = plt.subplots(1, 3, figsize=(8.4, 2.9))
for sig, c, ls, lab in [(0.0, 'k', '-', 'noise-free'), (0.2, 'r', '--', r'noise $0.2$')]:
    X = X0+sig*rng.standard_normal(X0.shape); S = np.linalg.svd(X-0*X.mean(1, keepdims=True), compute_uv=False)
    ax[0].semilogy(np.arange(1, 13), S[:12]**2/np.sum(S**2), c+ls, marker='o', ms=3, label=lab)
    print(lab, 'POD energy fractions (first 6):', np.round(S[:6]**2/np.sum(S**2), 4))
Xn = X0+0.2*rng.standard_normal(X0.shape)
ax[0].set_ylim(1e-5, 1); ax[0].set_xlabel('POD mode number'); ax[0].set_ylabel('energy fraction'); ax[0].legend(fontsize=8)
lam_t = np.array([s1+1j*w1, s1-1j*w1, s2+1j*w2, s2-1j*w2])
for r, c, mk, lab in [(4, 'k', 'o', r'DMD rank 4, noise-free'), (4, 'r', 's', r'DMD rank 4, noise $0.2$')]:
    lam = dmd(X0 if 'free' in lab else Xn, r); ax[1].plot(lam.imag, lam.real, mk, color=c, mfc='none', ms=6, label=lab); print(lab, np.round(np.sort_complex(lam), 3))
lam12 = dmd(Xn, 12); print('rank 12 noisy: real parts', np.round(np.sort(lam12.real), 2))
ax[1].plot(lam_t.imag, lam_t.real, 'g+', ms=10, label='truth'); ax[1].axhline(0, color='gray', lw=0.6)
ax[1].set_xlabel(r'frequency $\omega=\mathrm{Im}\,\lambda$'); ax[1].set_ylabel(r'growth rate $\mathrm{Re}\,\lambda$'); ax[1].legend(fontsize=7, loc='lower center'); ax[1].set_ylim(-0.8, 0.3); ax[1].set_xlim(-9, 9)
U, S, Vh = np.linalg.svd(X0, full_matrices=False); a = (S[:4, None]*Vh[:4]); ax[2].plot(a[0], a[1], 'k-', lw=0.8, label='modes 1,2'); ax[2].plot(a[2]+0, a[3], 'r--', lw=0.8, label='modes 3,4')
ax[2].set_xlabel('POD coefficient $a_{2j-1}$'); ax[2].set_ylabel('POD coefficient $a_{2j}$'); ax[2].legend(fontsize=8); ax[2].set_aspect('equal', adjustable='datalim')
fig.tight_layout(); save(fig, 'ch32_more_poddmd', params=dict(waves=[(w1, s1, k1, a1), (w2, s2, k2, a2)], m=m, n=n, dt=dt, noise=[0, 0.2], seed=6))
