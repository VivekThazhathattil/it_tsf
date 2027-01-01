"""Validating a DNS of the Taylor-Green vortex (Re=1600): budget closure vs resolution (ch13 more2). Uses cache/tgv_N*.npz from tgv_solver.py."""
from figstyle import *
import os
Ns = [N for N in (32, 64, 96, 128) if os.path.exists('cache/tgv_N%d.npz' % N)]
D = {N: np.load('cache/tgv_N%d.npz' % N) for N in Ns}; nu = 1/1600.
fig, ax = plt.subplots(1, 3, figsize=(10.8, 3.0)); sty = {32: ('r', '--'), 64: ('b', '-.'), 96: ('g', ':'), 128: ('k', '-')}
Nref = Ns[-1]; eref = D[Nref]['out'][:, 2]; tref = D[Nref]['out'][:, 0]
eta9 = (nu**3/np.interp(9.0, tref, eref))**0.25; print('eta(t=9)=', eta9)
for N in Ns:
    o = D[N]['out']; t, k, e = o[:, 0], o[:, 1], o[:, 2]; c, ls = sty[N]
    ax[0].plot(t, e, c, ls=ls, label='$N=%d$' % N)
    dk = -np.gradient(k, t); m = (t > 1) & (t < 9.7); ax[1].semilogy(t[m], np.abs(dk-e)[m]/e[m], c, ls=ls)
    sp = D[N]['spec']; kk = np.arange(len(sp)); m = (kk >= 1) & (sp > 0); ax[2].loglog(kk[m], sp[m], c, ls=ls)
    print('N', N, 'kmax', N//3, 'kmax*eta', N//3*eta9, 'eps_peak %.5f' % e.max(), 'rel to ref %.3f' % (e.max()/eref.max()), 'k(10) %.5f' % k[-1], 'budget max resid %.4f' % np.max((np.abs(dk-e)/e)[(t > 1) & (t < 9.7)]), 'E(kmax)/Emax (3-shell avg) %.3f' % ((lambda q: q[N//3]/q.max())(np.convolve(sp, np.ones(3)/3, 'same'))))
ax[0].set_xlabel('$t$'); ax[0].set_ylabel(r'$\varepsilon(t)=\nu\langle\omega^2\rangle$'); ax[0].legend(fontsize=8, loc='upper left')
ax[1].set_xlabel('$t$'); ax[1].set_ylabel(r'$|\mathrm{d}k/\mathrm{d}t+\varepsilon|/\varepsilon$'); ax[1].set_ylim(1e-5, 1)
ax[2].set_xlabel(r'$\kappa$'); ax[2].set_ylabel(r'$E(\kappa)$ at $t=9$'); ax[2].set_ylim(1e-10, 1); ax[2].set_xlim(1, 60)
fig.tight_layout(); save(fig, 'ch13_more2_validate', source_data=['scripts/cache/tgv_N*.npz'], params=dict(Re=1600, Ns=Ns))
