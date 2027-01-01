"""Ch29 more: intermittency from a lognormal multiplicative cascade (eps_r = product of j weights, r=L 2^-j) with the refined similarity hypothesis du_r=(eps_r r)^{1/3} xi, xi~N(0,1): PDFs of increments and flatness vs scale."""
from figstyle import *
rng = np.random.default_rng(3); mu = 0.25; J = 12; R = 2000
sig2 = mu*np.log(2); lev = [np.ones((R, 1))]
for j in range(J):
    W = np.exp(rng.normal(-sig2/2, np.sqrt(sig2), size=(R, 2**(j+1)))); lev.append(np.repeat(lev[-1], 2, axis=1)*W)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0)); xi = np.linspace(-10, 10, 101)
for j, ls, c in zip([1, 4, 8, 12], ['-', '--', '-.', ':'], 'krbc'):
    e = lev[j].ravel(); r = 2.0**-j; e = np.tile(e, max(1, 4_000_000//e.size))
    du = (e*r)**(1/3)*rng.standard_normal(e.size); h, b = np.histogram(du/du.std(), bins=xi, density=True)
    ax[0].semilogy(0.5*(b[1:]+b[:-1]), np.where(h > 0, h, np.nan), ls, color=c, label=fr'$r/L=2^{{-{j}}}$')
ax[0].semilogy(xi, np.exp(-xi**2/2)/np.sqrt(2*np.pi), 'g-', lw=0.6, label='Gaussian'); ax[0].set_ylim(1e-7, 1); ax[0].set_xlim(-10, 10)
ax[0].set_xlabel(r'$\delta u_r/\langle\delta u_r^2\rangle^{1/2}$'); ax[0].set_ylabel('PDF'); ax[0].legend(fontsize=6.5, loc='lower center', ncol=2)
rr = np.array([2.0**-j for j in range(1, J+1)]); FF = np.array([3*np.mean(lev[j]**(4/3))/np.mean(lev[j]**(2/3))**2 for j in range(1, J+1)])
ax[1].loglog(rr, FF, 'ko', ms=3, label='cascade'); ax[1].loglog(rr, 3*(1/rr)**(4*mu/9), 'r--', label=r'$3(L/r)^{4\mu/9}$, $\mu=0.25$'); ax[1].axhline(3, color='gray', lw=0.6, ls=':')
ax[1].set_xlabel(r'$r/L$'); ax[1].set_ylabel(r'flatness $F(r)$'); ax[1].legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch29_more_interm', params=dict(mu=mu, J=J, R=R, seed=3)); print(FF, 3*(1/rr)**(4*mu/9))
