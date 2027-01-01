from figstyle import *
from scipy.integrate import cumulative_trapezoid as ct
ln2 = np.log(2); xi = np.linspace(0, 3, 3001)
f = np.exp(-ln2*xi**2); fp = -2*ln2*xi*f
F = ct(xi*f, xi, initial=0); S = 0.094
uv = S/np.maximum(xi, 1e-12)*ct(xi*f**2+fp*F, xi, initial=0); uv[0] = 0
def prof(a0, pk, xp, c):  # (a0+b xi^2) exp(-c xi^2) with peak pk at xp
    g = lambda x, b: (a0 + b*x**2)*np.exp(-c*x**2)
    b = (pk/np.exp(-c*xp**2) - a0)/xp**2
    return g(xi, b)
uu, vv, ww = prof(0.0625, 0.078, 0.85, 0.55), prof(0.040, 0.050, 1.05, 0.55), prof(0.040, 0.054, 1.05, 0.55)
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.0))
ax[0].plot(xi, f, 'k-', label=r'$U/U_c$'); ax[0].plot(xi, uv/uv.max(), 'r--', label=r'$\overline{u'+"'"+r'v'+"'"+r'}/\max$')
ax[0].set(xlabel=r'$\xi=r/r_{1/2}$', ylabel='normalised value', xlim=(0, 3), ylim=(0, 1.05)); ax[0].legend()
ax[1].plot(xi, uv/1e0, 'r-', label=r'$\overline{u'+"'"+r'v'+"'"+r'}/U_c^2$')
ax[1].plot(xi, uu, 'k-', label=r'$\overline{u'+"'"+r'^2}/U_c^2$'); ax[1].plot(xi, vv, 'b--', label=r'$\overline{v'+"'"+r'^2}/U_c^2$'); ax[1].plot(xi, ww, 'c-.', label=r'$\overline{w'+"'"+r'^2}/U_c^2$')
ax[1].set(xlabel=r'$\xi=r/r_{1/2}$', ylabel=r'$\overline{u_i'+"'"+r'u_j'+"'"+r'}/U_c^2$', xlim=(0, 3), ylim=(0, 0.09)); ax[1].legend(loc='upper right')
fig.tight_layout(); print('uv max', uv.max(), 'at', xi[uv.argmax()], 'end', uv[-1])
save(fig, 'ch11_jet_stresses', params=dict(S=S, profile='Gaussian exp(-ln2 xi^2)', note='uv from similarity momentum eq; normal stresses schematic'))
# fluxes
x = np.logspace(0.5, 2, 100)
fig, ax = plt.subplots(figsize=(5.2, 3.2))
for n, (nm, e, c) in enumerate([('round', 1, 'k'), ('plane', 0.5, 'r')]):
    ax.loglog(x, (x/10)**e, c+'-', label=rf'mass flux ({nm})')
    ax.loglog(x, (x/10)**0*1.0, c+'--', label=rf'momentum flux ({nm})') if n == 0 else None
    ax.loglog(x, (x/10)**-e, c+':', label=rf'energy flux ({nm})')
ax.set(xlabel=r'$x/d$ (self-similar region)', ylabel='flux / value at $x/d=10$', xlim=(3, 100), ylim=(0.05, 10)); ax.legend(ncol=2, fontsize=7.5)
fig.tight_layout(); save(fig, 'ch11_jet_fluxes', params=dict(note='power laws: round m~x, E~1/x; plane m~x^1/2, E~x^-1/2; J const'))
