import numpy as np, figstyle as fs
plt = fs.plt
P, N1, N2 = 10., 1., 4.
al = np.linspace(0, 1, 401); lg = lambda x: 0.5*np.log2(1+x)
R1 = lg(al*P/N1); R2 = lg((1-al)*P/(al*P+N2))
C1, C2 = lg(P/N1), lg(P/N2); tau = np.linspace(0, 1, 100)
fig, ax = plt.subplots()
ax.plot(R1, R2, 'k-', label=r'superposition coding, $\alpha\in[0,1]$'); ax.plot(tau*C1, (1-tau)*C2, 'r--', label='time sharing, full power in every slot')
for a, mk in [(0.3, 'bo')]: ax.plot([lg(a*P/N1)], [lg((1-a)*P/(a*P+N2))], mk, label=r'$\alpha=0.3$')
ax.set_xlabel('strong-user rate $R_1$ (bit per use)'); ax.set_ylabel('weak-user rate $R_2$ (bit per use)'); ax.legend(loc='upper right', fontsize=8)
fs.save(fig, 'ch07_more4_bc', params=dict(P=P, N1=N1, N2=N2))
print('C1', C1, 'C2', C2, 'alpha .3', lg(3/N1), lg(7/(3+N2)), 'alpha .5', lg(5), lg(5/(5+4)))
t = 1/C1; print('TS at R1=1: tau', 1/C1, 'R2', (1-1/C1)*C2)
# same R2=0.5 : alpha so that R2=0.5
from scipy.optimize import brentq
a = brentq(lambda a: lg((1-a)*P/(a*P+N2))-0.5, 0, 1); print('R2=0.5 alpha', a, 'R1', lg(a*P/N1), 'TS R1 at R2=.5', (1-0.5/C2)*C1)
