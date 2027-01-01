"""Ch29 more: statistical convergence of even moments <x^p> of Gaussian and Laplace (heavy tailed) samples: relative standard error vs number of independent samples N (Monte Carlo vs formula)."""
from figstyle import *
from scipy.special import factorial2, factorial
rng = np.random.default_rng(1); Ns = np.unique(np.logspace(2, 4.7, 8).astype(int)); reps = 300; ps = [(2, '-', 'k'), (4, '--', 'r'), (6, '-.', 'b'), (8, ':', 'c')]
b = 1/np.sqrt(2)
dists = [('Gaussian', lambda s: rng.standard_normal(s), lambda n: float(factorial2(n-1, exact=True))), ('Laplace (flatness 6)', lambda s: rng.laplace(0, b, s), lambda n: float(factorial(n, exact=True))*b**n)]
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for a, (name, draw, m) in zip(ax, dists):
    est = {p: np.zeros((len(Ns), reps)) for p, _, _ in ps}
    for i, N in enumerate(Ns):
        for r in range(reps):
            x = draw(N)
            for p, _, _ in ps: est[p][i, r] = np.mean(x**p)
    for p, ls, c in ps:
        a.loglog(Ns, np.sqrt((m(2*p)/m(p)**2-1)/Ns), ls, color=c, label=f'$p={p}$'); a.loglog(Ns, est[p].std(1)/m(p), 'o', color=c, ms=3)
    a.text(0.05, 0.05, name, transform=a.transAxes, fontsize=8); a.set_xlabel(r'independent samples $N$'); a.set_ylabel(r'relative error of $\langle x^p\rangle$'); a.legend(fontsize=7, loc='upper right'); a.set_ylim(1e-3, 30)
fig.tight_layout(); save(fig, 'ch29_more_conv', params=dict(reps=reps, Ns=list(Ns)))
for name, draw, m in dists: print(name, [(p, m(2*p)/m(p)**2-1) for p in (2, 4, 6, 8)])
