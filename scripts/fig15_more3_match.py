"""Resolved energy fraction in the log layer versus y/Delta (matching height for wall models) and DES switching (ch15 more3)."""
from figstyle import *
import fig14_more3_resolved as rs
k_over_ut2 = 1/np.sqrt(0.09); kap = 0.41; Lfac = k_over_ut2**1.5*kap      # L/y = k^{3/2}/(eps y) = (k/ut^2)^{3/2} kappa
CD = 0.65
if __name__ == '__main__':
    print('L/y', Lfac)
    yD = np.array([0.5, 1, 2, 3, 4, 5, 8]); out = []
    for q in yD: D = rs.Lk*(1/(Lfac*q)); out.append((rs.fr(D, 'sharp'), rs.fr(D, 'gauss'))); print('y/Delta', q, 'sharp %.2f gauss %.2f' % out[-1])
    yy = np.logspace(-0.5, 1.2, 40); fs = [rs.fr(rs.Lk/(Lfac*q), 'sharp') for q in yy]; fg = [rs.fr(rs.Lk/(Lfac*q), 'gauss') for q in yy]
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    ax[0].semilogx(yy, fs, 'k-', label='sharp cutoff'); ax[0].semilogx(yy, fg, 'r--', label='Gaussian filter'); ax[0].axhline(0.8, color='g', ls=':'); ax[0].set_xlabel(r'$y/\Delta$'); ax[0].set_ylabel('resolved fraction of the local $k$'); ax[0].legend(loc='lower right'); ax[0].set_ylim(0, 1)
    # DES: switching height y_s = CD*Delta, Delta = max(dx,dz,dy) ~ dx ; modelled-viscosity ratio
    yd = np.logspace(-2, 0, 200)
    for (a, c, ls) in ((0.05, 'k', '-'), (0.2, 'r', '--'), (1.0, 'b', '-.'), (2.0, 'm', ':')):
        ys = CD*a; ratio = np.where(yd < ys, 1.0, (CD*a/yd)**2); ax[1].loglog(yd, ratio, color=c, ls=ls, label=r'$\Delta/\delta=%.2f$' % a)
    ax[1].set_xlabel(r'$y/\delta$'); ax[1].set_ylabel(r'$\nu_t/\nu_t^{\rm RANS}$'); ax[1].legend(loc='lower left', fontsize=7); ax[1].axvline(1, color='g', ls=':'); ax[1].set_ylim(1e-4, 2)
    fig.tight_layout(); save(fig, 'ch15_more3_match', params=dict(k_over_ut2=k_over_ut2, kappa=kap, C_DES=CD))
