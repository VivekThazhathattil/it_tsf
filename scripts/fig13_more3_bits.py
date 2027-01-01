"""Bits needed for a DNS snapshot (reverse water-filling) and sampling/aliasing view of kmax*eta (ch13 more3)."""
from figstyle import *
from scipy.integrate import trapezoid
from scipy.optimize import brentq
def pope(k, L, eta, eps=1.0, C=1.5, p0=2, cL=6.78, beta=5.2, ce=0.40):
    fL = (k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe = np.exp(-beta*(((k*eta)**4+ce**4)**0.25-ce)); return C*eps**(2/3)*k**(-5/3)*fL*fe
L, eta = 1.0, 1e-3                          # L/eta = 1000
k = np.logspace(-0.3, np.log10(8/eta), 40000); E = pope(k, L, eta)
ke = trapezoid(E, k)
sig2 = E/(4*np.pi*k**2); dof = 2*4*np.pi*k**2          # real DOF per unit wavenumber (box side 2pi), variance per DOF
def rd(theta):
    m = sig2 > theta; bits = trapezoid(np.where(m, 0.5*np.log2(np.maximum(sig2, theta)/theta), 0)*dof, k)
    Dist = 0.5*trapezoid(np.minimum(sig2, theta)*dof, k)/ke; return bits, Dist, m
def theta_for(rel): return brentq(lambda lt: rd(10**lt)[1]-rel, -40, 5)
if __name__ == '__main__':
    kmax = 1.5/eta; Ndns = 3*kmax; raw = 3*Ndns**3*64
    print('kinetic energy', ke, 'raw bits', raw, 'N', Ndns)
    rels = np.logspace(-8, -1, 30); B = []
    for r in rels: th = theta_for(r); B.append(rd(10**th if False else th)[0] if False else rd(10**theta_for(r))[0])
    B = np.array(B)
    for r in (1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8):
        th = 10**theta_for(r); b, d, m = rd(th); kc = k[m].max(); print('rel', r, 'bits %.3g' % b, 'bits/raw %.3g' % (b/raw), 'kc*eta %.3f' % (kc*eta), 'bits per kept DOF %.2f' % (b/trapezoid(m*dof, k)), 'kept DOF %.3g' % trapezoid(m*dof, k))
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    th = 10**theta_for(1e-3)
    ax[0].loglog(k*eta, sig2/th, 'k-', label=r'$\sigma^2(\kappa)/\theta$'); ax[0].axhline(1, color='r', ls='--', label=r'water level $\theta$ ($D/k=10^{-3}$)')
    kc = k[sig2 > th].max(); ax[0].axvline(kc*eta, color='b', ls='-.', label=r'$\kappa_c\eta=%.2f$' % (kc*eta)); ax[0].set_ylim(1e-3, 1e12)
    ax[0].set_xlabel(r'$\kappa\eta$'); ax[0].set_ylabel(r'variance per mode / $\theta$'); ax[0].set_ylim(1e-3, 1e16); ax[0].legend(loc='upper left')
    ax[1].loglog(rels, B, 'k-', label='Gaussian bound $R(D)$'); ax[1].axhline(raw, color='r', ls='--', label='raw 64-bit DNS state'); ax[1].set_xlabel(r'relative distortion $D/k$'); ax[1].set_ylabel('bits per snapshot'); ax[1].legend(loc='lower left')
    save(fig, 'ch13_more3_bits', params=dict(L_over_eta=1000, box='2pi', model='Pope model spectrum'))
    # aliasing
    ket = np.linspace(0.2, 4, 80); frac = []; fd = []
    eps_k = 2*trapezoid(k**2*E, k)
    for a in ket:
        m = k > a/eta; frac.append(trapezoid(E[m], k[m])/ke); fd.append(2*trapezoid((k**2*E)[m], k[m])/eps_k)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    ax[0].semilogy(ket, frac, 'k-', label='energy beyond $\\kappa_{\\max}$'); ax[0].semilogy(ket, fd, 'r--', label='dissipation beyond $\\kappa_{\\max}$'); ax[0].axvline(1.5, color='b', ls='-.', lw=0.8)
    ax[0].set_xlabel(r'$\kappa_{\max}\eta$'); ax[0].set_ylabel('fraction of the total'); ax[0].legend(loc='lower left')
    for f, ls, c in ((0.5, '-', 'k'), (0.75, '--', 'r'), (1.0, '-.', 'b')):
        a = np.linspace(0.3, 3, 60); ratio = [pope(2*x/eta-f*x/eta, L, eta)/pope(f*x/eta, L, eta) for x in a]
        ax[1].semilogy(a, ratio, color=c, ls=ls, label=r'$\kappa=%.2f\,\kappa_{\max}$' % f)
    ax[1].set_xlabel(r'$\kappa_{\max}\eta$'); ax[1].set_ylabel(r'$E(2\kappa_{\max}-\kappa)/E(\kappa)$'); ax[1].legend(loc='lower left')
    save(fig, 'ch13_more3_alias', params=dict(L_over_eta=1000))
    for a in (0.5, 1.0, 1.5, 2.0): m = k > a/eta; print('kmax eta', a, 'E frac %.3g' % (trapezoid(E[m], k[m])/ke), 'eps frac %.3g' % (2*trapezoid((k**2*E)[m], k[m])/eps_k), 'alias ratio at kmax %.3g' % (pope(a/eta, L, eta)/pope(a/eta, L, eta)), 'at 0.5kmax %.3g' % (pope(1.5*a/eta, L, eta)/pope(0.5*a/eta, L, eta)))
