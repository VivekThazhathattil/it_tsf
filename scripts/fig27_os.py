"""Ch27: plane Poiseuille OS: neutral curve, critical point, spectra (Poiseuille, Couette)."""
from figstyle import *
from fig27_lib import *
from scipy.optimize import minimize_scalar, brentq
N = 80; D, D2, y, U, Upp = flows(N, 'poiseuille'); D4 = D2@D2
def gr(Re, al, flow=(U, Upp)):
    w, _ = os_eig(Re, al, flow[0], flow[1], D, D2, D4); return (w.imag*al).max()
als = np.linspace(0.3, 1.4, 56); Res = np.logspace(np.log10(1500), np.log10(2e5), 50)
Z = np.array([[gr(R, a) for a in als] for R in Res])
# critical point
f = lambda a: -gr(5772.22, a); r = minimize_scalar(f, bounds=(0.95, 1.1), method='bounded'); print('max omega_i at Re=5772.22', -r.fun, r.x)
def maxgr(Re): return -minimize_scalar(lambda a: -gr(Re, a), bounds=(0.8, 1.2), method='bounded').fun
Rec = brentq(maxgr, 5000, 6500, xtol=0.05); print('Re_c', Rec)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].contour(als, Res, Z, levels=[0], colors='k'); ax[0].contourf(als, Res, Z, levels=[0, 1], colors=['#ffd0d0'])
ax[0].plot(1.0205, Rec, 'ro', ms=4); ax[0].set_yscale('log'); ax[0].set_xlabel(r'$\alpha$'); ax[0].set_ylabel(r'$Re$')
ax[0].annotate(r'$Re_c\approx5772$', (1.0205, Rec), (0.45, 1800), arrowprops=dict(arrowstyle='->'), color='r'); ax[0].text(0.55, 2.5e4, 'unstable', color='r'); ax[0].text(1.1, 2000, 'stable')
for Rv, ls, c in [(5000, '-', 'k'), (5772.22, '--', 'r'), (10000, '-.', 'b'), (20000, ':', 'c')]:
    ax[1].plot(als, [gr(Rv, a) for a in als], ls, color=c, label=f'$Re={Rv:g}$')
ax[1].axhline(0, color='gray', lw=0.6); ax[1].set_ylim(-0.012, 0.0045); ax[1].set_xlabel(r'$\alpha$'); ax[1].set_ylabel(r'$\omega_i=\alpha c_i$'); ax[1].legend(loc='lower left',fontsize=7)
save(fig, 'ch27_os_neutral', params=dict(N=N, Re_c=Rec))
