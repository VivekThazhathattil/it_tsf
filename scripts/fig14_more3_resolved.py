"""Resolved kinetic-energy fraction of LES filters versus Delta/L from the model spectrum (ch14 more3)."""
from figstyle import *
from scipy.integrate import trapezoid
def pope(k, L, eta, eps=1.0, C=1.5, p0=2, cL=6.78, beta=5.2, ce=0.40):
    fL = (k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe = np.exp(-beta*(((k*eta)**4+ce**4)**0.25-ce)); return C*eps**(2/3)*k**(-5/3)*fL*fe
eta = 1e-3; k = np.logspace(-2.5, np.log10(10/eta), 60000); E = pope(k, 1.0, eta)
ke = trapezoid(E, k)
# nu = eta^(4/3)*eps^(1/3) with eps=1
nu = eta**(4/3); eps = 2*nu*trapezoid(k**2*E, k); Lk = ke**1.5/eps
def fr(D, kind):
    if kind == 'sharp': m = k <= np.pi/D; return trapezoid(E[m], k[m])/ke
    if kind == 'gauss': return trapezoid(np.exp(-D**2*k**2/12)*E, k)/ke      # |G|^2 with G=exp(-D^2 k^2/24)
if __name__ == '__main__':
    print('k', ke, 'eps', eps, 'L_k', Lk, 'L/eta', Lk/eta)
    Dr = np.logspace(-2.2, 0, 60)*Lk
    fs = np.array([fr(D, 'sharp') for D in Dr]); fg = np.array([fr(D, 'gauss') for D in Dr]); k41 = np.clip(1-1.05*(Dr/Lk)**(2/3), 0, 1)
    for n in (2, 4, 8, 12, 16, 32, 64): D = Lk/n; print('L/D', n, 'sharp %.3f gauss %.3f k41 %.3f' % (fr(D, 'sharp'), fr(D, 'gauss'), max(0, 1-1.05*(1/n)**(2/3))), 'kc eta %.2f' % (np.pi/D*eta))
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    ax[0].semilogx(Dr/Lk, fs, 'k-', label='sharp cutoff'); ax[0].semilogx(Dr/Lk, fg, 'r--', label=r'Gaussian ($\hat G=e^{-\Delta^2\kappa^2/24}$)'); ax[0].semilogx(Dr/Lk, k41, 'b-.', label=r'$-5/3$ law: $1-1.05(\Delta/L)^{2/3}$')
    ax[0].axhline(0.8, color='g', ls=':'); ax[0].set_xlabel(r'$\Delta/L$'); ax[0].set_ylabel('resolved fraction of $k$'); ax[0].set_ylim(0, 1.02); ax[0].legend(loc='lower left')
    ax[1].loglog(k*Lk, E/(ke*Lk), 'k-', label='model $E(\\kappa)$'); D = Lk/12
    ax[1].loglog(k*Lk, np.exp(-D**2*k**2/12)*E/(ke*Lk), 'r--', label=r'filtered, Gaussian $\Delta=L/12$'); ax[1].axvline(np.pi/D*Lk, color='b', ls='-.', label=r'$\kappa_c=\pi/\Delta$'); ax[1].set_ylim(1e-9, 3); ax[1].set_xlim(0.1, 3e3)
    ax[1].set_xlabel(r'$\kappa L$'); ax[1].set_ylabel(r'$E(\kappa)L/k$'); ax[1].legend(loc='lower left')
    save(fig, 'ch14_more3_resolved', params=dict(L_over_eta=Lk/eta))
