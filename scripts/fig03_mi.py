from figstyle import *
hb = lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.9))
p = np.linspace(1e-4, .5, 400); ax[0].plot(p, 1-hb(p), 'k-'); ax[0].plot(.1, 1-hb(.1), 'ro')
ax[0].set_xlabel(r'noise probability $p=\Pr(Y\neq X)$'); ax[0].set_ylabel(r'$I(X;Y)$ (bits)'); ax[0].text(.12, .6, '0.531', color='r')
r = np.linspace(0, .99, 400); ax[1].plot(r, -.5*np.log2(1-r**2), 'k-'); ax[1].plot(.45, -.5*np.log2(1-.45**2), 'ro')
ax[1].set_xlabel(r'correlation coefficient $|\rho|$'); ax[1].set_ylabel(r'$I(u^\prime;v^\prime)$ (bits), Gaussian'); ax[1].set_ylim(0, 2)
print(1-hb(.1), -.5*np.log2(1-.45**2))
fig.tight_layout(); save(fig, 'ch03_mi')
