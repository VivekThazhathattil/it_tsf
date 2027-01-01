"""Peak of the Reynolds shear stress: -uv+ = 1 - y/h - dU+/dy+ for Spalding's profile (kappa=0.41, B=5.0) vs log-law estimate."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import brentq
kap, Bc = 0.41, 5.0
def yp(U): ku = kap*U; return U + np.exp(-kap*Bc)*(np.exp(ku)-1-ku-ku**2/2-ku**3/6)
def dyp(U): ku = kap*U; return 1 + kap*np.exp(-kap*Bc)*(np.exp(ku)-1-ku-ku**2/2)
def S(y): U = np.array([brentq(lambda u: yp(u)-v, 0, 40) for v in np.atleast_1d(y)]); return 1/dyp(U), U
print('U+(15)=', S(15.)[1][0], 'U+(5)=', S(5.)[1][0])
res = {}
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
for Re, c, ls in zip([180, 1000, 5200], 'krb', fs.LS):
    y = np.logspace(0, np.log10(Re), 600); s, U = S(y); uv = 1 - y/Re - s
    i = uv.argmax(); res[Re] = (y[i], uv[i], 1-2/np.sqrt(kap*Re), np.sqrt(Re/kap))
    ax[0].semilogx(y, uv, c, ls=ls, label=r'$Re_\tau=%d$' % Re)
    ax[0].plot(y[i], uv[i], c+'o')
    ax[1].plot(y/Re, uv, c, ls=ls)
ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$-\overline{u^\prime v^\prime}/u_\tau^2$'); ax[0].legend(loc='lower right')
ax[1].set_xlabel(r'$y/h$'); ax[1].set_ylabel(r'$-\overline{u^\prime v^\prime}/u_\tau^2$')
yy = np.linspace(0, 1, 50); ax[1].plot(yy, 1-yy, 'g:', label=r'total stress $1-y/h$'); ax[1].legend(loc='lower left', bbox_to_anchor=(0.25, 0.02), fontsize=8)
for a in ax: a.set_ylim(0, 1.05)
fig.tight_layout(); fs.save(fig, 'ch30_more4_stress', source_data=['analytic Spalding profile'], params=dict(kappa=kap, B=Bc, Re_tau=[180, 1000, 5200]))
for k, v in res.items(): print(k, 'peak y+=%.1f val=%.3f ; formula val=%.3f y+=%.1f' % v)
