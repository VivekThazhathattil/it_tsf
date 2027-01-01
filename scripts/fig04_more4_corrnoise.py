import numpy as np, figstyle as fs
plt = fs.plt
h = lambda p: -np.sum([q*np.log2(q) for q in np.atleast_1d(p) if q > 0])
d = 0.1; C1 = 1 - h([d, 1-d])
rho = np.linspace(-d/(1-d), 1, 400)
def cap(r):
    p11 = d*d + r*d*(1-d); p10 = d - p11
    return 2 - h([p11, p10, p10, 1-p11-2*p10])
C = np.array([cap(r) for r in rho])
fig, ax = plt.subplots()
ax.plot(rho, C, 'k-', label='correlated noise, exact')
ax.axhline(2*C1, color='r', ls='--', label=r'$2C_1$ (independent use)')
ax.plot([0, 1], [cap(0), cap(1)], 'bo', ms=5, label=r'$\rho=0$ and $\rho=1$')
ax.set_xlabel(r'noise correlation coefficient $\rho$'); ax.set_ylabel('capacity (bit per 2 uses)')
ax.legend(loc='upper left'); fs.save(fig, 'ch04_more4_corrnoise', params=dict(delta=d))
print('C1', C1, '2C1', 2*C1, 'rho=1', cap(1), 'rho=-0.111', cap(-d/(1-d)), 'rho=.5', cap(.5), 'rho=0', cap(0))
