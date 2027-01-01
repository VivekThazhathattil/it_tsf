"""Pope model spectrum (nu=eps=1 units): numbers and figures for comp2 items 202602171115-1132 (ch13)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import quad, cumulative_trapezoid as ct
C, p0, cL, beta, ce = 1.5, 2, 6.78, 5.2, 0.40   # Pope (2000), Turbulent Flows, ch. 6
def E(k, L):
    x = k * L
    return C * k**(-5/3) * (x / np.sqrt(x**2 + cL))**(5/3 + p0) * np.exp(-beta * (((k)**4 + ce**4)**0.25 - ce))
k = np.logspace(-6, 1.5, 20001)
def stats(L):
    e = E(k, L); ke = np.trapezoid(e, k); eps = np.trapezoid(2 * k**2 * e, k)
    Le = ke**1.5 / eps; L11 = np.pi / (2 * (2 * ke / 3)) * np.trapezoid(e / k, k)
    kp = k[np.argmax(e)]; D = ct(2 * k**2 * e, k, initial=0) / eps
    kd = k[np.argmax(2 * k**2 * e)]
    return dict(ke=ke, eps=eps, Le=Le, L11=L11, kp=kp, D=D, kd=kd, e=e)
if __name__ == '__main__':
    for L in [300, 3000, 30000]:
        s = stats(L); D = s['D']
        f = lambda kk: np.interp(kk, k, D)
        print(f"L/eta={L}: eps={s['eps']:.4f} L_eps/eta={s['Le']:.0f} L11/L_eps={s['L11']/s['Le']:.3f} k_peak*L_eps={s['kp']*s['Le']:.2f} "
              f"k_peak*L={s['kp']*L:.2f} k_diss_peak*eta={s['kd']:.3f}")
        print("  frac dissipation below k*eta=0.01,0.03,0.1,0.2,0.5,1: ", [round(float(f(q)), 4) for q in [.01, .03, .1, .2, .5, 1]],
              " below k*L_eps=1,3,10:", [round(float(f(q / s['Le'])), 5) for q in [1, 3, 10]])
        j = np.searchsorted(k, 0.1)
        # k*eta where E falls to half the -5/3 law
        r = s['e'] / (C * k**(-5/3)); m = (k > 0.05) & (k < 5)
        print("  E/E_K41 = 0.5 at k*eta=", k[m][np.argmax(r[m] < 0.5)])
        # energy fraction in k<kc
        for kcL in [0.5, 1, 3, 10]:
            kc = kcL / s['Le']; msk = k < kc
            print(f"  kc*L_eps={kcL}: energy fraction below kc {np.trapezoid(s['e'][msk], k[msk])/s['ke']:.3f}")
    # Pao closure numbers
    a = 1.5 * C
    print("Pao: exponent 1 at k*eta=", (1 / a)**0.75, " dissipation-spectrum peak k*eta=", (1 / (4 * a))**0.75, " 50% dissipated at ", end='')
    kk = np.logspace(-3, 1, 4001); Dp = 1 - np.exp(-a * kk**(4/3)); print(kk[np.argmax(Dp > .5)])
    # production = gaussian in ln k at kf=1 (units: L_f=1), eps=1, nu small
    nu = 1e-6; ee = 1.0; k2 = np.logspace(-2.5, 2.5, 40001)
    for w in [0.3, 0.6, 1.0]:
        P = np.exp(-0.5 * (np.log(k2) / w)**2) / k2; P /= np.trapezoid(P, k2)
        aa = 1.5 * C * nu * ee**(-1/3)
        integrand = P * np.exp(aa * k2**(4/3)); I = ct(integrand, k2, initial=0)
        Pi = np.exp(-aa * k2**(4/3)) * I; En = C * Pi * ee**(-1/3) * k2**(-5/3)
        kp = k2[np.argmax(En)]; dl = np.gradient(np.log(Pi + 1e-300), np.log(k2))
        print(f"Pao production width {w}: k_peak/k_f={kp:.3f}, Pi(kp)/eps={np.interp(kp,k2,Pi):.3f}, cumulative production at kp={ct(P,k2,initial=0)[np.argmax(En)]:.3f}")
    # ---- figures
    cols = ['k', 'r', 'b']
    fig, ax = plt.subplots()
    for i, L in enumerate([300, 3000]):
        s = stats(L); ax.loglog(k * s['Le'], s['e'] / (s['ke'] * s['Le']), color=cols[i], ls=fs.LS[i], label=fr'$L_{{\rm m}}/\eta={L}$')
    kk = np.logspace(-1.7, -0.3, 10); ax.loglog(kk, 0.35 * kk**2, 'g:', lw=1); ax.text(0.03, 0.002, r'$\propto k^{2}$', color='g')
    kk = np.logspace(0.3, 1.8, 10); ax.loglog(kk, 0.1 * kk**(-5/3), 'm:', lw=1); ax.text(12, 3e-5, r'$\propto k^{-5/3}$', color='m')
    ax.set_xlim(1e-2, 1e2); ax.set_ylim(1e-6, 2); ax.set_xlabel(r'$k\,L_\varepsilon$  with  $L_\varepsilon=k_{\rm tke}^{3/2}/\varepsilon$'); ax.set_ylabel(r'$E(k)\,L_\varepsilon/k_{\rm tke}$'); ax.legend(loc='lower left')
    fs.save(fig, 'ch13_comp_specL', params=dict(model='Pope 2000 ch6'))
    fig, ax = plt.subplots()
    for i, L in enumerate([300, 3000, 30000]):
        e = E(k, L); ax.loglog(k, e * k**(5/3) / C, color=cols[i], ls=fs.LS[i], label=fr'$L_{{\rm m}}/\eta={L}$')
    ax.set_xlim(1e-4, 3); ax.set_ylim(1e-4, 2); ax.set_xlabel(r'$k\eta$'); ax.set_ylabel(r'$E(k)\,/\,[C\varepsilon^{2/3}k^{-5/3}]$'); ax.legend(loc='lower left')
    fs.save(fig, 'ch13_comp_kolscaled', params=dict(model='Pope 2000 ch6'))
    s = stats(3000); fig, ax = plt.subplots()
    ax.semilogx(k, s['D'], 'k-', label=r'dissipated below $k$: $D(k)/\varepsilon$')
    ax.semilogx(k, 1 - s['D'], 'r--', label=r'flux through $k$: $\Pi(k)/\varepsilon\approx1-D(k)/\varepsilon$')
    dd = 2 * k**2 * s['e']; ax.semilogx(k, dd / dd.max() * 0.5, 'b-.', label=r'dissipation spectrum $2\nu k^2E$ (scaled)')
    ax.set_xlim(1e-3, 3); ax.set_ylim(-0.02, 1.05); ax.set_xlabel(r'$k\eta$'); ax.set_ylabel('fraction of $\\varepsilon$'); ax.legend(loc='center left', bbox_to_anchor=(0.0, 0.55))
    fs.save(fig, 'ch13_comp_flux', params=dict(model='Pope 2000 ch6', L_over_eta=3000))
