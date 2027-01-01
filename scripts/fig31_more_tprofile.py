"""ch31 more: (3) mean temperature profile of channel flow from an eddy diffusivity, Theta+ = Pr_t/kappa ln y+ + beta(Pr)."""
from figstyle import *
from fig30_more_model import *
Rt = 1000; m = channel(Rt, n=20000); yp = m['yp']; nut = m['nut']
def theta(Pr, Prt):  # constant-flux layer: dTheta+/dy+ = 1/(1/Pr + nu_t+/Pr_t)
    return ct(1/(1/Pr+nut/Prt), yp, initial=0)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for Pr, c, ls in [(0.025, 'k', '-'), (0.71, 'r', '--'), (7.0, 'b', '-.')]:
    T = theta(Pr, 0.85); ax[0].semilogx(yp[(yp > 0.5) & (yp < 500)], T[(yp > 0.5) & (yp < 500)], c+ls, label=r'$\mathrm{Pr}=%g$' % Pr)
    i = np.searchsorted(yp, 300); beta = T[i]-0.85/0.41*np.log(300); print('Pr', Pr, 'Theta+ at 10,100,500', np.interp([10, 100, 500], yp, T), 'beta(300)', beta)
ax[0].semilogx(yp[(yp > 0.5) & (yp < 500)], m['U'][(yp > 0.5) & (yp < 500)], 'g:', lw=1.8, label=r'$U^+$ ($\mathrm{Pr}=1$ analogue)')
ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$\Theta^+$'); ax[0].legend(fontsize=8, loc='upper left')
Prts = np.linspace(0.6, 1.1, 11)
for Pr, c, ls in [(0.71, 'r', '--'), (7.0, 'b', '-.')]:
    v = np.array([np.interp(500, yp, theta(Pr, p)) for p in Prts]); ax[1].plot(Prts, v, c+ls, label=r'$\mathrm{Pr}=%g$' % Pr); print('Pr', Pr, 'Theta+(500) at Prt=0.6,0.85,1.1', v[[0, 5, -1]])
ax[1].set_xlabel(r'$\mathrm{Pr}_t$'); ax[1].set_ylabel(r'$\Theta^+$ at $y^+=500$'); ax[1].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch31_more_tprofile', params=dict(Ret=Rt, Prt=0.85, Pr=[0.025, 0.71, 7.0]))
