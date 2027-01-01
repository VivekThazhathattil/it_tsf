from figstyle import *
def kb(p, q): return p*np.log2(p/q)+(1-p)*np.log2((1-p)/(1-q))
q = np.linspace(.02, .95, 500); a, b = .2, .7
fig, ax = plt.subplots(figsize=(4.8, 3.1))
ax.plot(q, kb(a, q), 'k--', label=r'$D(P^{(1)}\|Q)$'); ax.plot(q, kb(b, q), 'b-.', label=r'$D(P^{(2)}\|Q)$')
ax.plot(q, .5*kb(a, q)+.5*kb(b, q), 'r-', label='average, equal priors'); ax.plot(q, np.maximum(kb(a, q), kb(b, q)), 'g:', lw=2, label='worst case')
ax.plot(.45, .5*kb(a, .45)+.5*kb(b, .45), 'ro'); ax.set_ylim(0, 1); ax.set_xlabel(r'parameter $q$ of the code distribution $Q=\mathrm{Bern}(q)$'); ax.set_ylabel('redundancy (bits/symbol)'); ax.legend()
print(kb(a, .45), kb(b, .45), kb(b, a))
fig.tight_layout(); save(fig, 'ch03_mixcode')
