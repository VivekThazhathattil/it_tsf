"""Channel-flow DNS cost versus Re_tau from wall-unit grid rules (ch13 more3)."""
from figstyle import *
from scipy.integrate import quad
kap = 0.41; dxp, dzp, cfl, Tfl, cps = 8.0, 4.0, 0.5, 20.0, 2e-6
def dy(yp):  # wall-normal spacing in wall units: 0.3 at wall, 2*eta+ for y+>=30, eta+=(kap y+)^(1/4)
    e = lambda y: 2*(kap*y)**0.25
    return np.where(yp < 30, 0.3+(e(30)-0.3)*yp/30, e(np.maximum(yp, 1e-9)))
def cost(Re):
    Ny = 2*quad(lambda y: 1/dy(y), 0, Re, points=[30], limit=200)[0]
    Nx, Nz = 2*np.pi*Re/dxp, np.pi*Re/dzp; N = Nx*Ny*Nz
    Uc = np.log(Re)/kap+5.2; dt = cfl*dxp/Uc; steps = Tfl*Re/dt
    return Nx, Ny, Nz, N, dt, steps, N*steps*cps/3600, 12*8*N/1e9
if __name__ == '__main__':
    for Re in (180, 1000, 5200, 20000): print(Re, ['%.3g' % v for v in cost(Re)])
    Res = np.logspace(2, 5, 40); R = np.array([cost(r) for r in Res])
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    yp = np.logspace(-1, 3.7, 300); ax[0].loglog(yp, dy(yp), 'k-', label=r'$\Delta y^+$ used')
    ax[0].loglog(yp, 2*(kap*yp)**0.25, 'r--', label=r'$2\eta^+=2(\kappa y^+)^{1/4}$'); ax[0].axhline(dxp, color='b', ls='-.', label=r'$\Delta x^+=8$'); ax[0].axhline(dzp, color='c', ls=':', label=r'$\Delta z^+=4$')
    ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel('grid spacing in wall units'); ax[0].legend(loc='lower right')
    ax[1].loglog(Res, R[:, 3], 'k-', label=r'$N$ (grid points)'); ax[1].loglog(Res, R[:, 5], 'r--', label='time steps'); ax[1].loglog(Res, R[:, 6], 'b-.', label='core-hours')
    ax[1].loglog(Res, 1e8*(Res/1000)**2.75, 'k:', lw=0.8); ax[1].text(1.3e4, 3e10, r'$\propto Re_\tau^{2.75}$', fontsize=8)
    for r in (1000, 5200): ax[1].axvline(r, color='g', ls=':', lw=0.8)
    ax[1].set_xlabel(r'$Re_\tau$'); ax[1].set_ylabel('count'); ax[1].legend(loc='lower right')
    save(fig, 'ch13_more3_cost', params=dict(dxp=dxp, dzp=dzp, cfl=cfl, Tfl=Tfl, core_s_per_point_step=cps))
