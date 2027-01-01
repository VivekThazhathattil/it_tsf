"""Lilly constant measured on the model spectrum as a function of the cutoff wavenumber, and the SGS fraction of dissipation (ch14 more2)."""
from figstyle import *
from scipy.integrate import cumulative_trapezoid as cumtr
def pope(k, L, eta, eps=1.0, C=1.5, p0=2, cL=6.78, beta=5.2, ce=0.40):
    fL = (k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe = np.exp(-beta*(((k*eta)**4+ce**4)**0.25-ce)); return C*eps**(2/3)*k**(-5/3)*fL*fe
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.0))
eps = 1.0
for Leta, c, ls in [(100, 'r', '--'), (1000, 'k', '-'), (10000, 'b', '-.')]:
    eta = 1e-3; L = Leta*eta; nu = eta**(4/3)*eps**(1/3)
    k = np.logspace(np.log10(0.05/L), np.log10(30/eta), 40000); E = pope(k, L, eta)
    diss = cumtr(2*nu*k**2*E, k, initial=0); Pi = eps-diss      # flux through k = dissipation at higher k
    S2 = cumtr(k**2*E, k, initial=0)                            # <S_ij S_ij> of resolved field
    Delta = np.pi/k; Cs2 = Pi/(Delta**2*(2*S2)**1.5)
    keta = k*eta; sel = (k > 3/L) & (keta < 1.2)
    ax[0].semilogx(keta[sel], np.sqrt(Cs2[sel]), c, ls=ls, label=r'$L/\eta=%d$' % Leta)
    j = np.argmin(np.abs(keta-0.02)); print('L/eta', Leta, 'Cs at k eta=0.02:', np.sqrt(Cs2[j]), ' at 0.1:', np.sqrt(Cs2[np.argmin(np.abs(keta-0.1))]), ' at 0.3:', np.sqrt(Cs2[np.argmin(np.abs(keta-0.3))]), ' at 1:', np.sqrt(Cs2[np.argmin(np.abs(keta-1))]))
ax[0].axhline((1/np.pi)*(1.5*1.5)**-0.75, color='gray', ls=':'); ax[0].set_xlabel(r'$\kappa_c\eta$'); ax[0].set_ylabel(r'$C_s$ (equilibrium value)'); ax[0].legend(fontsize=8, loc='lower left'); ax[0].set_ylim(0, 0.3)
# right: Cs vs kc L at fixed Re showing low-kc behaviour
eta = 1e-3; L = 1000*eta; nu = eta**(4/3)
k = np.logspace(np.log10(0.05/L), np.log10(30/eta), 40000); E = pope(k, L, eta)
diss = cumtr(2*nu*k**2*E, k, initial=0); Pi = eps-diss; S2 = cumtr(k**2*E, k, initial=0); Cs = np.sqrt(Pi/((np.pi/k)**2*(2*S2)**1.5))
sel = (k*L > 1) & (k*eta < 1)
ax[1].semilogx(k[sel]*L, Cs[sel], 'k'); ax[1].axhline((1/np.pi)*(1.5*1.5)**-0.75, color='gray', ls=':'); ax[1].set_xlabel(r'$\kappa_cL$ ($L/\eta=1000$)'); ax[1].set_ylabel(r'$C_s$'); ax[1].set_ylim(0, 0.35)
for q in (2, 5, 10, 30, 100): print('kcL', q, 'Cs', np.interp(q, k*L, Cs))
fig.tight_layout(); save(fig, 'ch14_more2_cs')
