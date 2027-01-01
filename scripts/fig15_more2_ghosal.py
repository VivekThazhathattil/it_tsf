"""Truncation error of the convective term vs Smagorinsky SGS term, scale by scale (ch15 more2)."""
from figstyle import *
C = 1.5; u1 = 1.0; ell = 1.0; eps = u1**3/ell   # u' = 1, eps = u'^3/ell
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.0))
Delta_over_h = [1, 2, 4]; Dl = 0.1   # Delta/ell = 0.1
kc = np.pi/(Dl*ell); nuT = 2/(3*C)*eps**(1/3)*kc**(-4/3)
print('kc', kc, 'nuT', nuT)
for r, c, ls in zip(Delta_over_h, ['k', 'r', 'b'], ['-', '--', '-.']):
    h = Dl*ell/r; kk = np.logspace(-0.5, np.log10(np.pi/h), 300); kh = kk*h
    err2 = np.abs(kk-np.sin(kh)/h)         # |k - k~| 2nd-order central
    R = u1*err2/(nuT*kk**2)
    ax[0].loglog(kk/kc, R, c, ls=ls, label=r'$\Delta/h=%d$' % r)
    j = np.argmax(R > 1); print('Delta/h', r, 'k/kc where R=1 :', kk[j]/kc if R.max() > 1 else None, ' R at kc', np.interp(kc, kk, R), 'at k=3:', np.interp(3, kk, R))
ax[0].axhline(1, color='gray', ls=':'); ax[0].axvline(1, color='gray', ls=':'); ax[0].set_xlabel(r'$k/\kappa_c$'); ax[0].set_ylabel(r'$R_{\rm num}/R_{\rm sgs}$'); ax[0].legend(fontsize=8, loc='lower right')
r = 2; h = Dl*ell/r; kk = np.logspace(-0.5, np.log10(np.pi/h), 300); kh = kk*h
for name, kt, c, ls in [('2nd', np.sin(kh)/h, 'r', '--'), ('4th', (4/3*np.sin(kh)-np.sin(2*kh)/6)/h, 'b', '-.'), ('6th', (3/2*np.sin(kh)-3/10*np.sin(2*kh)+1/30*np.sin(3*kh))/h, 'g', ':')]:
    R = u1*np.abs(kk-kt)/(nuT*kk**2); ax[1].loglog(kk/kc, R, c, ls=ls, label='central, order '+name[0])
    print(name, 'R=1 at k/kc', kk[np.argmax(R > 1)]/kc if R.max() > 1 else 'never (max %.2f)' % R.max())
ax[1].axhline(1, color='gray', ls=':'); ax[1].set_xlabel(r'$k/\kappa_c$ ($\Delta/h=2$)'); ax[1].set_ylabel(r'$R_{\rm num}/R_{\rm sgs}$'); ax[1].legend(fontsize=8, loc='lower right')
fig.tight_layout(); save(fig, 'ch15_more2_ghosal', params=dict(C=C, Dl=Dl))
