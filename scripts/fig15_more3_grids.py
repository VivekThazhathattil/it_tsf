"""Grid counts of wall-resolved vs wall-modelled LES of a flat-plate turbulent boundary layer (ch15 more3)."""
from figstyle import *
from scipy.integrate import quad
x0, W, Nd, dxp, dzp, r, dtp = 0.1, 0.1, 20, 50., 20., 1.05, 0.4   # x in units of L; span W L; delta/Delta; stretching ratio
def prof(Re, x):
    Rx = Re*x; d = 0.37*x*Rx**-0.2; cf = 0.0576*Rx**-0.2; ut = np.sqrt(cf/2); return d, ut      # delta/L, u_tau/U
def counts(Re):
    dl = lambda x: prof(Re, x)[0]
    Nwm = W*Nd**3*quad(lambda x: 1/dl(x)**2, x0, 1)[0]
    def nwr_per_area(x):
        d, ut = prof(Re, x); sp = Re*ut; dp = d*sp       # wall units per L ; delta+
        ny = np.log(1+(r-1)*dp)/np.log(r); return ny*sp**2/(dxp*dzp)
    Nwr = W*quad(nwr_per_area, x0, 1)[0]
    d0, u0 = prof(Re, x0); dt_wm = 0.5*d0/Nd; dt_wr = dtp/(Re*u0**2)
    T = 10.0; return Nwm, Nwr, T/dt_wm, T/dt_wr
if __name__ == '__main__':
    Res = np.logspace(5, 10, 21); C = np.array([counts(R) for R in Res])
    for R in (1e6, 1e7, 1e8, 1e9, 1e10):
        a = counts(R); print('Re_L %.0e' % R, 'N_WM %.3g N_WR %.3g ratio %.3g steps_WM %.3g steps_WR %.3g pointsteps ratio %.3g' % (a[0], a[1], a[1]/a[0], a[2], a[3], a[1]*a[3]/(a[0]*a[2])), 'delta+ at x=L: %.0f' % (prof(R, 1.0)[0]*R*prof(R, 1.0)[1]))
    sl = lambda y: np.polyfit(np.log(Res[Res >= 1e7]), np.log(y[Res >= 1e7]), 1)[0]
    print('slopes N_WM %.2f N_WR %.2f' % (sl(C[:, 0]), sl(C[:, 1])), 'cost WM %.2f WR %.2f' % (sl(C[:, 0]*C[:, 2]), sl(C[:, 1]*C[:, 3])))
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    ax[0].loglog(Res, C[:, 1], 'k-', label='wall-resolved'); ax[0].loglog(Res, C[:, 0], 'r--', label='wall-modelled'); ax[0].set_xlabel(r'$Re_L=UL/\nu$'); ax[0].set_ylabel('grid points'); ax[0].legend(loc='upper left')
    ax[1].loglog(Res, C[:, 1]*C[:, 3], 'k-', label='wall-resolved'); ax[1].loglog(Res, C[:, 0]*C[:, 2], 'r--', label='wall-modelled'); ax[1].set_xlabel(r'$Re_L$'); ax[1].set_ylabel('grid points $\\times$ time steps'); ax[1].legend(loc='upper left')
    save(fig, 'ch15_more3_grids', params=dict(x0=x0, W=W, Nd=Nd, dxp=dxp, dzp=dzp, r=r, dtp=dtp))
