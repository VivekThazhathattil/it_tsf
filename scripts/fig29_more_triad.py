"""Ch29 more: a single triad of 2D turbulence: da1/dt=c(k2^2-k3^2)a2a3 etc. Energy and enstrophy are conserved; the middle mode is unstable and energy goes to the lowest wavenumber (Fjortoft)."""
from figstyle import *
from scipy.integrate import solve_ivp
k = np.array([1.0, 2.0, 2.5]); c = 1.0; K2 = k**2
def rhs(t, a): return [c*(K2[1]-K2[2])*a[1]*a[2], c*(K2[2]-K2[0])*a[2]*a[0], c*(K2[0]-K2[1])*a[0]*a[1]]
a0 = [0.02, 1.0, 0.02]; s = solve_ivp(rhs, [0, 14], a0, rtol=1e-11, atol=1e-13, dense_output=True); t = np.linspace(0, 14, 1500); a = s.sol(t)
E = 0.5*a**2; Et = E.sum(0); Z = (K2[:, None]*E).sum(0)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for i, (ls, cl) in enumerate(zip(['-', '--', '-.'], 'krb')): ax[0].plot(t, E[i], ls, color=cl, label=fr'$E_{i+1}$, $k_{i+1}={k[i]}$')
ax[0].plot(t, Et, ':', color='g', label='$E_1+E_2+E_3$'); ax[0].set_xlabel(r'time $t$ (with $c\,a_2(0)=1$)'); ax[0].set_ylabel(r'mode energy $E_n=a_n^2/2$'); ax[0].set_ylim(0, 0.75); ax[0].legend(fontsize=6.5, loc='upper center', ncol=2)
d1, d3 = E[0]-E[0, 0], E[2]-E[2, 0]; ax[1].plot(d1, d3, 'k-', label='simulation'); xx = np.linspace(0, d1.max(), 10); ax[1].plot(xx, (K2[1]-K2[0])/(K2[2]-K2[1])*xx, 'r--', label=r'slope $(k_2^2-k_1^2)/(k_3^2-k_2^2)$')
ax[1].set_xlabel(r'$E_1(t)-E_1(0)$'); ax[1].set_ylabel(r'$E_3(t)-E_3(0)$'); ax[1].legend(fontsize=7, loc='upper left')
fig.tight_layout(); save(fig, 'ch29_more_triad', params=dict(k=list(k), a0=a0))
print(abs(Et/Et[0]-1).max(), abs(Z/Z[0]-1).max(), E[:, 0], E.max(1), E.min(1), (E*t[None, :]).sum(1)/t.sum() if False else E.mean(1))
