"""ch32 more: how well does a grid with maximum wavenumber k_max resolve dissipation? (model spectrum, three Reynolds numbers)"""
from figstyle import *
from fig32_more_model import *
nu = 1.5e-5; eps = 1.0; eta = (nu**3/eps)**0.25
k = np.geomspace(1e-2/eta*1e-3, 3/eta, 200000)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
km = np.array([0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5])
for LE, c, ls in [(100, 'k', '-'), (400, 'r', '--'), (1600, 'b', '-.')]:
    L = LE*eta; k = np.geomspace(1e-3/L, 6/eta, 200000); E = Ek(k, eps, nu, L); D = 2*nu*k**2*E; Dtot = trapezoid(D, k)
    cum = cumulative_trapezoid(D, k, initial=0)/Dtot; ax[0].semilogx(k*eta, k*D/Dtot, c+ls, label=r'$L/\eta=%d$' % LE)
    ax[1].plot(k*eta, 1-cum, c+ls); ek = trapezoid(E, k)
    print('L/eta', LE, 'Re_lambda approx', np.sqrt(20/3*ek**2/(eps*nu)) if False else np.sqrt(20*ek/3*(2/3*ek)/ (15*nu*0+1e-30))*0, 'peak of k D at k eta=', k[np.argmax(k*D)]*eta,
          'missed dissipation at k_max*eta=', km, np.round(1-np.interp(km/eta, k, cum), 4), 'E(kmax)/E_peak-ish: kD at 1.5 over max', np.interp(1.5/eta, k, k*D)/np.max(k*D))
    print('  Re_lambda', np.sqrt(20/3*(ek)**2/(eps*nu)))
ax[0].set_xlabel(r'$k\eta$'); ax[0].set_ylabel(r'$kD(k)/\varepsilon$'); ax[0].legend(fontsize=8, loc='upper left'); ax[0].set_xlim(1e-3, 6)
ax[1].set_yscale('log'); ax[1].set_xlim(0, 3); ax[1].set_ylim(1e-5, 1); ax[1].set_xlabel(r'$k_{\max}\eta$'); ax[1].set_ylabel(r'fraction of $\varepsilon$ missed')
ax[1].axvline(1.5, color='gray', ls=':', lw=0.8)
fig.tight_layout(); save(fig, 'ch32_more_dnsres', params=dict(L_over_eta=[100, 400, 1600], spectrum='Pope model (quoted constants)'))
