"""ch32 more: inertial-range plateau of the compensated spectrum versus L/eta, and dissipation bias from a finite probe length."""
from figstyle import *
from fig32_more_model import *
nu, eps = 1.5e-5, 1.0; eta = (nu**3/eps)**0.25; C1 = 18/55*1.5
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for LE, c, ls in [(100, 'k', '-'), (415, 'r', '--'), (2000, 'b', '-.'), (10000, 'm', ':')]:
    L = LE*eta; k1 = np.geomspace(0.02/L, 2.0/eta, 300); e = E11(k1, eps, nu, L); ax[0].loglog(k1*eta, e*k1**(5/3)/(C1*eps**(2/3)), c+ls, label=r'$L/\eta=%d$' % LE)
    i = np.argmax(e*k1**(5/3)); print('L/eta', LE, 'max compensated', (e*k1**(5/3)/(C1*eps**(2/3))).max(), 'eps from max plateau', (e*k1**(5/3)/(C1*eps**(2/3))).max()**1.5)
ax[0].axhline(1, color='gray', lw=0.6); ax[0].set_ylim(0.05, 1.5); ax[0].set_xlim(2e-4, 2); ax[0].set_xlabel(r'$k_1\eta$'); ax[0].set_ylabel(r'$E_{11}k_1^{5/3}/(C_1\varepsilon^{2/3})$'); ax[0].legend(fontsize=7, loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=2)
L = 415*eta; k1 = np.geomspace(0.5, 2e4, 4000); e = E11(k1, eps, nu, L); full = trapezoid(k1**2*e, k1); lo = np.geomspace(0.3, 12, 40)
r = [trapezoid(k1**2*e*(np.sin(k1*l*eta/2)/(k1*l*eta/2))**2, k1)/full for l in lo]; ax[1].plot(lo, r, 'k-')
for l in [1, 2, 4, 8]: print('l/eta', l, 1-np.interp(l, lo, r))
ax[1].set_xlabel(r'probe length $\ell/\eta$'); ax[1].set_ylabel(r'$\varepsilon_{\rm measured}/\varepsilon$ (gradient method)'); ax[1].set_ylim(0.5, 1.02); ax[1].axhline(1, color='gray', lw=0.6)
fig.tight_layout(); save(fig, 'ch32_more_epsest', params=dict(L_over_eta=[100, 415, 2000, 10000], nu=nu, eps=eps, C1=C1))
