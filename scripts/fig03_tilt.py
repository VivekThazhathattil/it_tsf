from figstyle import *
t0, t1 = .3, .6
lam = np.linspace(0, 1, 501)
Z = t0**(1-lam)*t1**lam+(1-t0)**(1-lam)*(1-t1)**lam
th = t0**(1-lam)*t1**lam/Z
g1, g0 = np.log2(t1/t0), np.log2((1-t1)/(1-t0)); f = th*g1+(1-th)*g0
i = np.argmin(abs(f)); ls = lam[i]; print(ls, th[i], -np.log2(Z.min()))
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.9))
ax[0].plot(lam, th, 'k-'); ax[0].axhline(t0, color='0.6', ls=':'); ax[0].axhline(t1, color='0.6', ls=':'); ax[0].plot(ls, th[i], 'ro')
ax[0].set_xlabel(r'tilt $\lambda$'); ax[0].set_ylabel(r'$P_\lambda(1)$')
ax[1].plot(lam, f, 'k-'); ax[1].axhline(0, color='0.6', lw=.6); ax[1].plot(ls, 0, 'ro')
ax[1].set_xlabel(r'tilt $\lambda$'); ax[1].set_ylabel(r'$\mathbb{E}_{P_\lambda}[g]$ (bits)')
fig.tight_layout(); save(fig, 'ch03_tilt')
