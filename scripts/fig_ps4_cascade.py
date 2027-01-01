"""PS T1/T4/T5/T8/T9: lognormal multiplicative cascade model of increments, with dissipation-range cutoff."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(3); mu = 0.25; nlev = 14; Ls = 2.0**np.arange(nlev+1); M = 400000  # r_n = L 2^-n
# eps_n = prod of W; W=exp(g), g ~ N(-s2/2, s2), s2 = mu ln2 so <W>=1  -> <eps^q> ~ r^{-mu q(q-1)/2}
s2 = mu*np.log(2); lw = rng.normal(-s2/2, np.sqrt(s2), (M, nlev)); lneps = np.cumsum(lw, 1)   # level n=1..nlev
lneps = np.hstack([np.zeros((M, 1)), lneps]); xi = rng.normal(size=(M, nlev+1))
n_eta = 11  # r_eta = L 2^-11 : Kolmogorov scale of the model
def du(n):  # increment at scale r_n=L 2^-n, units U; Gaussian carrier times (eps_r r)^{1/3}
    if n <= n_eta: return np.exp(lneps[:, n]/3)*2.0**(-n/3)*xi[:, n]
    return du(n_eta)*2.0**(-(n-n_eta))      # r<eta: smooth, du = r * gradient
ns = np.arange(0, nlev+1)
F = np.array([np.mean(du(n)**4)/np.mean(du(n)**2)**2 for n in ns])
print('flatness n=0,5,11,14', F[[0, 5, 11, 14]], 'theory 3*2^(4mu n/9)', 3*2.0**(4*mu*np.array([0, 5, 11])/9))
# structure-function exponents
rs = 2.0**(-ns)
def zeta(p, lo, hi):
    S = np.array([np.mean(np.abs(du(n))**p) for n in ns]); sl = np.polyfit(np.log(rs[lo:hi+1]), np.log(S[lo:hi+1]), 1)[0]; return sl
for p in (2, 4, 6): print('p', p, 'inertial', zeta(p, 1, 10), 'K41', p/3, 'theory', p/3-mu*p*(p-3)/18, 'diss range', zeta(p, 12, 14))
# PDFs of standardised increments
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.1))
ax[0].semilogy(ns, F, 'ko', ms=4); nn = np.linspace(0, n_eta, 50); ax[0].semilogy(nn, 3*2.0**(4*mu*nn/9), 'r--', label=r'$3(L/r)^{4\mu/9}$')
ax[0].set_yticks([3,4,5,6,7]); ax[0].set_yticklabels(['3','4','5','6','7']); ax[0].minorticks_off(); ax[0].axvline(n_eta, color='b', ls=':'); ax[0].set_xlabel(r'$\log_2(L/r)$'); ax[0].set_ylabel(r'flatness $F(r)$'); ax[0].legend(loc='upper left'); ax[0].text(n_eta-.2, 3.4, r'$r=\eta$', color='b', ha='right', fontsize=9)
ax[0].text(.97, .05, '(a)', transform=ax[0].transAxes, ha='right')
bins = np.linspace(-14, 14, 120); cx = .5*(bins[1:]+bins[:-1])
for j, n in enumerate((1, 6, 11)):
    x = du(n); x = x/x.std(); h, _ = np.histogram(x, bins, density=True); ax[1].semilogy(cx, h, color='krb'[j], ls=fs.LS[j], label=r'$L/r=2^{%d}$' % n)
ax[1].semilogy(cx, np.exp(-cx**2/2)/np.sqrt(2*np.pi), 'g:', label='Gaussian'); ax[1].set_ylim(1e-6, 2); ax[1].set_xlim(-10, 10); ax[1].set_xlabel(r'$\delta u_r/\sigma(r)$'); ax[1].set_ylabel('PDF'); ax[1].legend(loc='upper right', fontsize=7.5); ax[1].text(.03, .88, '(b)', transform=ax[1].transAxes)
for j, n in enumerate((11, 12, 14)):
    x = du(n); x = x/x.std(); h, _ = np.histogram(x, bins, density=True); ax[2].semilogy(cx, h, color='krb'[j], ls=fs.LS[j], label=r'$L/r=2^{%d}$' % n)
ax[2].set_ylim(1e-6, 2); ax[2].set_xlim(-10, 10); ax[2].set_xlabel(r'$\delta u_r/\sigma(r)$'); ax[2].set_ylabel('PDF'); ax[2].legend(loc='upper right', fontsize=7.5); ax[2].text(.03, .88, '(c)', transform=ax[2].transAxes)
fig.subplots_adjust(wspace=0.38); fs.save(fig, 'ch29_ps_cascadepdf', params=dict(mu=mu, n_eta=n_eta, samples=M))
# T9: variance of ln eps_r, and moments of eps_r
print('var ln eps_r', [np.var(lneps[:, n]) for n in (1, 5, 10)], 'theory mu*ln2*n', [mu*np.log(2)*n for n in (1, 5, 10)])
for n in (5, 10): print('n', n, '<eps^2> ', np.mean(np.exp(2*lneps[:, n])), 'theory 2^{n mu}', 2.0**(n*mu))
# T8: ratio <du^p>/<du^p>_K41 at n=10 (L/r=1024)
for p in (2, 4, 6, 8): print('p', p, 'ratio', 2.0**(-10*(-mu*p*(p-3)/18)), 'MC', np.mean(np.abs(du(10))**p)/(np.mean(np.abs(du(0))**p)*2.0**(-10*p/3))/ (np.mean(np.abs(du(0))**p)/np.mean(np.abs(du(0))**p)) )
