"""Ch28 more: stratified flow over a hill: dividing streamline h_d=H(1-Fr) (energy argument, uniform N) and hydrostatic lee-wave wavelength 2 pi U/N."""
from figstyle import *
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0)); Fr = np.linspace(0, 1.5, 300)
ax[0].plot(Fr, np.maximum(1-Fr, 0), 'k-', label=r'$h_d/H$'); ax[0].plot(Fr, np.minimum(Fr, 1), 'r--', label=r'fraction flowing over')
ax[0].plot(Fr, 1-np.minimum(Fr, 1), 'b-.', alpha=0)
ax[0].set_xlabel(r'$\mathrm{Fr}=U/(NH)$'); ax[0].set_ylabel('fraction of hill height'); ax[0].legend(fontsize=7, loc='upper center'); ax[0].set_ylim(0, 1.1)
U = np.linspace(1, 30, 100)
for N, ls, c in [(0.005, '-', 'k'), (0.01, '--', 'r'), (0.02, '-.', 'b')]: ax[1].plot(U, 2*np.pi*U/N/1e3, ls, color=c, label=f'$N={N}$ s$^{{-1}}$')
ax[1].set_xlabel(r'wind speed $U$ (m/s)'); ax[1].set_ylabel(r'wavelength $2\pi U/N$ (km)'); ax[1].legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch28_more_hill')
