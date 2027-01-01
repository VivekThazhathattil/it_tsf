"""wk3 item 25: size of the viscous corrections to the shedding frequency across the Reynolds-number range (Roshko 1954 fit, laminar shear-layer thickness scale)."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
Re = np.logspace(1.5, 6, 400); fit = 0.212*(1 - 21.2/Re)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
m = Re <= 2e3; ax[0].semilogx(Re[m], fit[m], 'k-', label='Roshko fit (laminar range)'); ax[0].semilogx(Re[~m], fit[~m], 'k:'); ax[0].axhline(0.212, color='r', ls='--', label='plateau $0.212$')
ax[0].axvspan(1e3, 2e5, color='0.9'); ax[0].set_xlabel(r'$\mathrm{Re}=UD/\nu$'); ax[0].set_ylabel('$St=fD/U$'); ax[0].set_ylim(0.1, 0.25); ax[0].legend(fontsize=8, loc='lower right')
ax[1].loglog(Re, 21.2/Re, 'k-', label=r'$21.2/\mathrm{Re}$ (Roshko correction)'); ax[1].loglog(Re, Re**-0.5, 'r--', label=r'$\mathrm{Re}^{-1/2}$ (laminar layer thickness$/D$)')
ax[1].axvspan(1e3, 2e5, color='0.9'); ax[1].set_xlabel(r'$\mathrm{Re}$'); ax[1].set_ylabel('relative viscous correction'); ax[1].legend(fontsize=8, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch27_wk_stplateau')
f = lambda r: 0.212*(1 - 21.2/r)
print('St at Re=100,300,1e3,1e4,2e5', [round(f(r), 4) for r in (100, 300, 1e3, 1e4, 2e5)], 'change 1e3->2e5 %', 100*(f(2e5)/f(1e3) - 1), 'corr 21.2/Re at 1e3, 2e5', 21.2/1e3, 21.2/2e5, 'Re^-1/2', 1e3**-0.5, 2e5**-0.5)
