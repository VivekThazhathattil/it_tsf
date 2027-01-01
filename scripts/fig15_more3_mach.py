"""Acoustic time-step restriction of compressible LES versus Mach number (ch15 more3)."""
from figstyle import *
M = np.logspace(-2, 0.3, 100); ratio = 1+1/M
D, Uj, c, dx, CFL, Lft = 0.05, 100., 340., 1e-3, 1.0, 30*0.05
if __name__ == '__main__':
    dta = CFL*dx/(Uj+c); dti = CFL*dx/Uj; print('M', Uj/c, 'dt_comp', dta, 'dt_inc', dti, 'steps/FT comp', Lft/Uj/dta, 'inc', Lft/Uj/dti, 'ratio', dti/dta)
    fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.loglog(M, ratio, 'k-', label=r'explicit compressible: $1+1/M$'); ax.axhline(1, color='r', ls='--', label='incompressible (convective CFL)')
    for m_ in (0.1, 0.3, 0.9): ax.plot(m_, 1+1/m_, 'bo')
    ax.set_xlabel('Mach number $M=U/c$'); ax.set_ylabel(r'$\Delta t_{\rm incomp}/\Delta t_{\rm comp}$'); ax.legend(loc='upper right'); save(fig, 'ch15_more3_mach')
