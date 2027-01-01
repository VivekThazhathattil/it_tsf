"""ch13 more4: exponential vs Gaussian longitudinal correlation with the same integral scale: dissipation integral."""
from figstyle import *
L, up, nu = 0.1, 1.0, 1.5e-5
r = np.linspace(0, 0.5, 600); k = np.logspace(0, 4.5, 600)
fE = np.exp(-r/L); fG = np.exp(-np.pi*r**2/(4*L**2))
E_E = (2/np.pi)*up**2*L/(1+(k*L)**2); E_G = (2/np.pi)*up**2*L*np.exp(-(k*L)**2/np.pi)
ux_E = lambda K: (2/np.pi)*up**2*(K/L-np.arctan(K*L)/L**2); ux_G = lambda K: (2/np.pi)*up**2*L*0+0
from scipy.integrate import quad
uxG = lambda K: quad(lambda q: q**2*(2/np.pi)*up**2*L*np.exp(-(q*L)**2/np.pi), 0, K)[0]
print('<ux^2> Gauss exact', np.pi*up**2/(2*L**2), 'numeric', uxG(2000.))
for K in (100, 300, 1000, 3000, 10000): print('K=%d: exp %.4g  Gauss %.4g  ratio %.3g ; eps_est exp %.4g Gauss %.4g' % (K, ux_E(K), uxG(K), ux_E(K)/uxG(K), 15*nu*ux_E(K), 15*nu*uxG(K)))
print('check int E11 dk: exp', quad(lambda q: (2/np.pi)*L/(1+(q*L)**2), 0, np.inf)[0], ' Gauss', quad(lambda q: (2/np.pi)*L*np.exp(-(q*L)**2/np.pi), 0, np.inf)[0])
print('lambda_f Gauss', 2*L/np.sqrt(np.pi))
Ks = np.logspace(0, 4.5, 200)
fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
ax[0].plot(r/L, fE, 'k-', label='exponential'); ax[0].plot(r/L, fG, 'r--', label='Gaussian'); ax[0].set_xlabel('$r/L$'); ax[0].set_ylabel('$f(r)$'); ax[0].legend()
ax[1].loglog(k*L, E_E/(up**2*L), 'k-', label='exponential'); ax[1].loglog(k*L, E_G/(up**2*L), 'r--', label='Gaussian'); ax[1].set_xlabel('$\\kappa_1L$'); ax[1].set_ylabel(r"$E_{11}/(u^{\prime 2}L)$"); ax[1].set_ylim(1e-8, 2); ax[1].legend(loc='lower left')
ax[2].loglog(Ks*L, ux_E(Ks)*L**2, 'k-', label='exponential'); ax[2].loglog(Ks*L, [uxG(K)*L**2 for K in Ks], 'r--', label='Gaussian'); ax[2].set_xlabel('$K_{\\max}L$'); ax[2].set_ylabel(r"$L^2\int_0^{K_{\max}}\kappa_1^2E_{11}\,d\kappa_1/u^{\prime 2}$"); ax[2].legend(loc='upper left')
fig.tight_layout(); save(fig, 'ch13_more4_expcorr', params=dict(L=L, up=up))
