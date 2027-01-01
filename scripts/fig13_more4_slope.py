"""ch13 more4: local slope and compensated spectrum of a model spectrum for several L/eta; width of the range with <=10% departure."""
from figstyle import *
def model(k, L, eta, C=1.5, p0=2, cL=6.78, beta=5.2, ce=0.40):
    return C*k**(-5/3)*(k*L/np.sqrt((k*L)**2+cL))**(5/3+p0)*np.exp(-beta*(((k*eta)**4+ce**4)**0.25-ce))
if __name__ == '__main__':
    eta = 1.0; Ls = [1e2, 1e3, 1e4, 1e5]; k = np.logspace(-4, 0.5, 6000)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.3)); rows = []
    for L, c, ls in zip(Ls, 'krbg', ['-', '--', '-.', ':']):
        E = model(k, L, eta); comp = E*k**(5/3)/1.5; slope = np.gradient(np.log(E), np.log(k))
        ax[0].semilogx(k*eta, comp, color=c, ls=ls, label=r'$L/\eta=10^{%d}$' % round(np.log10(L))); ax[1].semilogx(k*eta, slope, color=c, ls=ls)
        m10 = np.abs(comp-1) < 0.10; m_s = np.abs(slope+5/3) < 0.10
        r10 = (k[m10].min(), k[m10].max()) if m10.any() else (np.nan, np.nan); rs = (k[m_s].min(), k[m_s].max()) if m_s.any() else (np.nan, np.nan)
        rows.append((L, r10, np.log10(r10[1]/r10[0]) if m10.any() else 0, rs, np.log10(rs[1]/rs[0]) if m_s.any() else 0, comp.max(), comp[m10].max() if m10.any() else 0))
        print('L/eta=%g: comp within 10%%: k eta in [%.3g,%.3g] (%.2f decades); slope within 0.1: [%.3g,%.3g] (%.2f decades); max comp %.3f' % (L, r10[0], r10[1], rows[-1][2], rs[0], rs[1], rows[-1][4], comp.max()))
    ax[0].axhspan(0.9, 1.1, color='0.85'); ax[0].set_ylim(0, 1.6); ax[0].set_xlabel(r'$\kappa\eta$'); ax[0].set_ylabel(r'$\kappa^{5/3}E/(C\varepsilon^{2/3})$'); ax[0].legend(loc='upper center', ncol=2, fontsize=8)
    ax[1].axhline(-5/3, color='0.5', lw=0.8); ax[1].set_ylim(-8, 0.5); ax[1].set_xlabel(r'$\kappa\eta$'); ax[1].set_ylabel(r'$d\ln E/d\ln\kappa$')
    fig.tight_layout(); save(fig, 'ch13_more4_slope', params=dict(model='Pope model spectrum', C=1.5, cL=6.78, beta=5.2, ce=0.40))
