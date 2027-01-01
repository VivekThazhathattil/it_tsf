"""Grid points, time step and cost of pseudo-spectral DNS of forced HIT as function of Re_lambda (ch13 more2)."""
from figstyle import *
rho = 3.0   # box side / (u'^3/eps)  (assumption)
kmeta = 1.5; CFL = 0.5; vmax = 4.0*np.sqrt(3)   # max |u|_1 in units of u'
Rl = np.logspace(np.log10(30), np.log10(3000), 60)
def calc(Rl):
    Rel = Rl**2/15; ell = Rel**0.75      # ell/eta
    eta_box = (2*np.pi/rho)*Rel**-0.75   # eta in units where box = 2 pi
    N = 3*kmeta/eta_box                  # kmax=N/3 (integer wavenumbers, lowest wavenumber 1)
    h = 2*np.pi/N
    # u'=1, ell=u'^3/eps -> in box units ell=2pi/rho; time unit = ell/u'
    ellb = 2*np.pi/rho; dt = CFL*h/vmax; Te = ellb  # one large-eddy turnover (in units where u'=1)
    steps_per_T = Te/dt; tau_eta = (ellb/1.0)*Rel**-0.5   # tau_eta/ (ell/u') = Rel^{-1/2}
    return N, dt/tau_eta, steps_per_T
N, dtt, spT = calc(Rl)
for r in (50, 100, 140, 200, 400, 1000):
    n, d, s = calc(np.array(float(r))); print('Rl', r, 'N', round(float(n)), 'N^3 %.2e' % float(n)**3, 'dt/tau_eta %.3f' % float(d), 'steps/10T %.0f' % (10*float(s)), 'mem(GB, 3 fields x 8B x 10 work) %.1f' % (float(n)**3*3*8*10/1e9), 'rel cost %.1f' % (float(n)**3*float(s)/ (calc(np.array(100.))[0]**3*calc(np.array(100.))[2])))
fig, ax = plt.subplots(1, 2, figsize=(8.0, 3.0))
ax[0].loglog(Rl, N, 'k', label=r'$N$ (points per direction)')
for n, ls in [(256, ':'), (1024, '-.'), (4096, '--')]: ax[0].axhline(n, color='gray', ls=ls, lw=0.8); ax[0].text(31, n*1.07, r'$%d^3$' % n, fontsize=8)
ax[0].loglog(Rl, 0.28*Rl**1.5, 'r--', lw=0.8, label=r'$0.28\,Re_\lambda^{3/2}$')
ax[0].set_xlabel(r'$Re_\lambda$'); ax[0].set_ylabel('$N$'); ax[0].legend(fontsize=8, loc='lower right')
ref = calc(np.array(100.)); cost = N**3*spT/(ref[0]**3*ref[2])
ax[1].loglog(Rl, cost, 'k', label='cost per turnover')
ax[1].loglog(Rl, (Rl/100)**6, 'r--', lw=0.8, label=r'$\propto Re_\lambda^{6}$')
ax[1].set_xlabel(r'$Re_\lambda$'); ax[1].set_ylabel(r'cost relative to $Re_\lambda=100$'); ax[1].legend(fontsize=8)
ax2 = ax[1].twinx(); ax2.semilogx(Rl, dtt, 'b-.'); ax2.set_ylabel(r'$\Delta t/\tau_\eta$ (blue chain)', color='b'); ax2.set_ylim(0, 0.2); ax2.tick_params(colors='b')
fig.tight_layout(w_pad=2.5); save(fig, 'ch13_more2_cost', params=dict(rho=rho, kmeta=kmeta, CFL=CFL, vmax=vmax))
