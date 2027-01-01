"""Ch27: pseudospectra and resolvent norm for plane Couette."""
from figstyle import *
from fig27_lib import *
N = 56
fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.7), gridspec_kw=dict(width_ratios=[1.2, 1.2, 1]))
Re = 1000; al, be = 0.0, 1.0
lam, V, C = modal(N, Re, al, be, 'couette'); Ci = np.linalg.pinv(C); S = (C*lam)@Ci
xr = np.linspace(-0.12, 0.02, 70); xi = np.linspace(-0.6, 0.6, 61)
sm = np.array([[np.linalg.svd((xr_+1j*xi_)*np.eye(len(S))-S, compute_uv=False)[-1] for xr_ in xr] for xi_ in xi])
cs = ax[0].contour(xr, xi, np.log10(sm), levels=[-4, -3.5, -3, -2.5, -2], colors='gray', linewidths=0.7); ax[0].clabel(cs, fmt='%g', fontsize=6)
ax[0].plot(lam.real, lam.imag, 'k.', ms=3); ax[0].axvline(0, color='r', ls='--', lw=0.8); ax[0].set_xlim(-0.12, 0.02); ax[0].set_ylim(-0.6, 0.6)
ax[0].set_xlabel(r'Re$\,\lambda$'); ax[0].set_ylabel(r'Im$\,\lambda$'); ax[0].text(0.03, 0.93, r'Couette $Re=1000$, $\alpha=0,\beta=1$', transform=ax[0].transAxes, fontsize=7)
Re2 = 1000; xr = np.linspace(-0.04, 0.04, 70); xi = np.linspace(-0.6, 0.6, 61)
# Poiseuille alpha=1, Re=10000 pseudospectrum on a c-plane (lambda=-i alpha c)
lam2, V2, C2 = modal(N, 10000, 1.0, 0.0, 'poiseuille'); S2 = (C2*lam2)@np.linalg.pinv(C2)
xr2 = np.linspace(-0.03, 0.01, 60); xi2 = np.linspace(-0.6, 0.0, 55)
sm2 = np.array([[np.linalg.svd((a+1j*b)*np.eye(len(S2))-S2, compute_uv=False)[-1] for a in xr2] for b in xi2])
cs = ax[1].contour(xr2, xi2, np.log10(sm2), levels=[-4, -3.5, -3, -2.5, -2], colors='gray', linewidths=0.7); ax[1].clabel(cs, fmt='%g', fontsize=6)
ax[1].plot(lam2.real, lam2.imag, 'k.', ms=3); ax[1].axvline(0, color='r', ls='--', lw=0.8); ax[1].set_xlim(-0.03, 0.01); ax[1].set_ylim(-0.6, 0.0)
ax[1].set_xlabel(r'Re$\,\lambda$'); ax[1].text(0.03, 0.93, r'Poiseuille $Re=10^4$, $\alpha=1,\beta=0$', transform=ax[1].transAxes, fontsize=7)
print('poiseuille max Re lam', lam2.real.max())
for R, ls, c in [(100, ':', 'c'), (250, '-.', 'b'), (500, '--', 'r'), (1000, '-', 'k')]:
    l, Vv, Cc = modal(N, R, 0.0, 1.0, 'couette'); Cci = np.linalg.pinv(Cc); Sm = (Cc*l)@Cci
    om = np.linspace(-0.4, 0.4, 41); rn = [1/np.linalg.svd(-1j*o*np.eye(len(Sm))-Sm, compute_uv=False)[-1] for o in om]
    ax[2].semilogy(om, rn, ls, color=c, label=f'$Re={R}$'); print(R, max(rn), max(rn)/R**2)
ax[2].set_xlabel(r'$\omega$'); ax[2].set_ylabel('resolvent norm (energy)'); ax[2].legend(fontsize=7); ax[2].text(0.03, 0.05, r'Couette $\alpha=0,\beta=1$', transform=ax[2].transAxes, fontsize=7)
save(fig, 'ch27_pseudo', params=dict(N=N))
