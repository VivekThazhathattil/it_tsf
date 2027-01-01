"""lambda_2 of the supra-Laplacian of two layers (ring and randomly relabelled ring) versus interlayer coupling."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, networkx as nx, figstyle as fs, matplotlib.pyplot as plt
n = 100; rng = np.random.default_rng(3)
A1 = nx.to_numpy_array(nx.circulant_graph(n, [1, 2]))
perm = rng.permutation(n); A2 = A1[np.ix_(perm, perm)]
Lap = lambda A: np.diag(A.sum(1)) - A
L1, L2 = Lap(A1), Lap(A2); I = np.eye(n)
om = np.logspace(-3, 1.3, 90); l2 = []
for w in om:
    S = np.block([[L1 + w * I, -w * I], [-w * I, L2 + w * I]]); l2.append(np.linalg.eigvalsh(S)[1])
lav = np.linalg.eigvalsh((L1 + L2) / 2)[1]; l1 = np.linalg.eigvalsh(L1)[1]
fig, ax = plt.subplots()
ax.loglog(om, l2, 'k-', label=r'$\lambda_2$ (supra-Laplacian)')
ax.loglog(om, 2 * om, 'r--', label=r'$2\omega$')
ax.axhline(lav, color='b', ls='-.', label=r'$\lambda_2[(L_1+L_2)/2]$')
ax.axhline(l1, color='c', ls=':', label=r'$\lambda_2$ of one layer')
ax.set_xlabel(r'interlayer coupling $\omega$'); ax.set_ylabel(r'$\lambda_2$'); ax.legend(loc='lower right'); ax.set_ylim(1e-3, 3)
fs.save(fig, 'ch36_gt_g10supra', params=dict(n=n, seed=3))
print('lav', lav, 'l1', l1, 'l2 at w', [(round(w, 3), round(x, 4)) for w, x in zip(om[::10], l2[::10])])
# crossing
i = np.argmax(np.array(l2) < 2 * om * 0.999); print('departure omega ~', om[i])
