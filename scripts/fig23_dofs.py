"""Degrees of freedom (L/eta)^3 = Re^(9/4) and storage per snapshot; rate-distortion (reverse water-filling) of a K41 field."""
from fig23_common import *
Re = np.logspace(2, 6, 100); N = Re**2.25
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].loglog(Re, N, 'k-', label=r'$N=(L/\eta)^3=Re_L^{9/4}$')
ax[0].loglog(Re, 24*N/1e12, 'r--', label=r'storage of one snapshot (TB), 3 doubles/point')
for Rv, lab in [(1e4, r'$10^4$'), (1e5, r'$10^5$')]:
    print('Re', Rv, 'N', Rv**2.25, 'TB', 24*Rv**2.25/1e12, 'L/eta', Rv**0.75)
ax[0].set_xlabel(r'$Re_L=u_0L/\nu$'); ax[0].set_ylabel('count / TB'); ax[0].legend(fontsize=7)
# reverse water-filling: model spectrum E(k)=k^(-5/3) exp(-5.2 k/k_eta), per-mode variance S=E/(4 pi k^2)
k = np.arange(1, 257); keta = 150.0; E = k**(-5/3)*np.exp(-5.2*k/keta); S = E/(4*np.pi*k**2); w = 4*np.pi*k**2   # modes per shell
tot = (S*w).sum()
def rate(theta, g):
    d = np.minimum(S, theta/g); D = (d*g*w).sum()/(S*g*w).sum(); R = (0.5*np.log2(np.maximum(S*g/theta, 1))*w).sum()/w.sum(); kc = k[S*g > theta].max() if (S*g > theta).any() else 0
    return D, R, kc
res = {}
for g, nm, c, ls in [(np.ones_like(k), 'energy error', 'k', '-'), (k**2.0, 'enstrophy (gradient) error', 'r', '--')]:
    th = np.logspace(np.log10((S*g).max())+0.1, np.log10((S*g).min())-6, 400); out = np.array([rate(t, g) for t in th])
    ax[1].semilogx(out[:, 0], out[:, 1], color=c, ls=ls, label=nm)
    for dtarget in [1e-1, 1e-2, 1e-3, 1e-4]:
        i = np.argmin(abs(np.log(out[:, 0]/dtarget))); print(nm, 'D', dtarget, 'R bits/mode', round(out[i, 1], 4), 'k_cut', out[i, 2])
ax[1].set_xlabel(r'error $D/\sigma^2$'); ax[1].set_ylabel('bits per mode'); ax[1].invert_xaxis(); ax[1].legend(fontsize=7); ax[1].set_yscale('log')
fs.save(fig, 'ch23_dofs', params=dict(keta=keta, kmax=256))
