"""Spectral eddy viscosity measured a priori in the Taylor-Green DNS (t=9): nu_t(k|kc) = -T_sgs(k)/(2 k^2 E(k)); and the Heisenberg-type plateau (ch14 more2)."""
from figstyle import *
import scipy.fft as sf, sys
N = 64; nu = 0.006
Uall = np.load('cache/hit_N64.npz')['u'].astype(float)
k1 = np.fft.fftfreq(N, 1/N); kz1 = np.fft.rfftfreq(N, 1/N); K = np.array(np.meshgrid(k1, k1, kz1, indexing='ij')); kk = np.sqrt((K**2).sum(0)); M = 3*N//2
wt = np.ones(len(kz1))*2; wt[0] = 1; wt[-1] = 1
def pad(Uh):
    P = np.zeros((M, M, M//2+1), complex); h = N//2; idx = np.r_[0:h, M-h:M]; src = np.r_[0:h, N-h:N]
    P[np.ix_(idx, idx, np.arange(h))] = Uh[np.ix_(src, src, np.arange(h))]; return P
def prod_hat(a, b):
    pa = sf.irfftn(pad(a)*M**3, s=(M, M, M)); pb = sf.irfftn(pad(b)*M**3, s=(M, M, M)); P = sf.rfftn(pa*pb)/M**3
    out = np.zeros_like(a); h = N//2; idx = np.r_[0:h, M-h:M]; dst = np.r_[0:h, N-h:N]
    out[np.ix_(dst, dst, np.arange(h))] = P[np.ix_(idx, idx, np.arange(h))]; return out
shell = np.rint(kk).astype(int)
def shells(f): return np.bincount(shell.ravel(), (wt*f).ravel(), minlength=N)[:N//2+1]
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.0)); Esum = 0; acc = {6: [0, 0], 10: [0, 0]}; ns = 0
for snap in Uall[::2]:
    U = np.array([sf.rfftn(c)/N**3 for c in snap]); ns += 1; Esum = Esum+shells(0.5*np.sum(np.abs(U)**2, axis=0))
    pr = {}
    for i in range(3):
        for j in range(i, 3): pr[i, j] = prod_hat(U[i], U[j]); pr[j, i] = pr[i, j]
    for kc in acc:
        m = (kk <= kc+0.5); Ub = U*m; T = np.zeros_like(kk, dtype=float)
        for i in range(3):
            for j in range(3):
                tau = pr[i, j]*m-prod_hat(Ub[i], Ub[j]); T += np.real(np.conj(Ub[i])*(-1j*K[j]*tau))
        acc[kc][0] = acc[kc][0]+shells(T); acc[kc][1] = acc[kc][1]+shells(0.5*np.sum(np.abs(Ub)**2, axis=0))
E = Esum/ns; ks = np.arange(len(E))
for kc, c, ls in [(6, 'r', '--'), (10, 'b', '-.')]:
    Tsh, Eb = acc[kc][0]/ns, acc[kc][1]/ns
    nut = -Tsh/(2*np.maximum(ks, 1)**2*np.maximum(Eb, 1e-300)); sel = (ks >= 1) & (ks <= kc)
    nuinf = (2/3)*1.5**-1.5*np.sqrt(E[kc]/kc)
    ax[0].plot(ks[sel]/kc, nut[sel]/nuinf, c, ls=ls, label=r'$\kappa_c=%d$' % kc)
    print('kc', kc, 'E(kc)', E[kc], 'nu_inf(Heis)', nuinf, 'nut/nuinf at k=1..kc:', np.round(nut[1:kc+1]/nuinf, 2), 'mol nu', nu, 'flux Pi(kc)=', -Tsh.sum(), 'nu_t(2..kc/2) mean', nut[2:kc//2+1].mean())
ax[0].axhline(1, color='gray', ls=':'); ax[0].set_xlabel(r'$\kappa/\kappa_c$'); ax[0].set_ylabel(r'$\nu_t(\kappa|\kappa_c)/\nu_t^{\infty}$'); ax[0].legend(fontsize=8)
ax[1].loglog(ks[1:], E[1:], 'k'); ax[1].loglog(ks[2:12], 1.5*0.108**(2/3)*ks[2:12]**(-5/3), 'r--', lw=0.8, label=r'$-5/3$, $C=1.5$')
ax[1].set_xlabel(r'$\kappa$'); ax[1].set_ylabel(r'$E(\kappa)$'); ax[1].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch14_more2_specvisc', source_data=['scripts/cache/hit_N64.npz'], params=dict(N=N, nu=nu))
