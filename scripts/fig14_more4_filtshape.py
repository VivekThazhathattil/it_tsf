"""ch14 more4: SGS dissipation <Pi> of the same Burgers field for Gaussian, box and sharp-cutoff filters with the same nominal width Delta."""
from figstyle import *
from fig14_more4_sgsdiss import *
uh, _ = burgers_field(2.0); u = np.fft.ifft(uh).real; eps = nu*np.mean(np.fft.ifft(1j*k*uh).real**2)
Ds = np.logspace(-1.7, 0.3, 30); P = {kd_: [] for kd_ in ('gauss', 'box', 'sharp')}
for D in Ds:
    for kind in P: P[kind].append(np.mean(sgs(uh, D, kind)[3])/eps)
for D in (0.02, 0.1, 0.3, 1.0):
    p = {kind: sgs(uh, D, kind)[3] for kind in P}; c = lambda a, b: np.corrcoef(a, b)[0, 1]
    print('Delta %.2f: <Pi>/eps gauss %.3f box %.3f sharp %.3f ; corr(gauss,box) %.3f corr(gauss,sharp) %.3f ; min Pi sharp %.2e' % (D, p['gauss'].mean()/eps, p['box'].mean()/eps, p['sharp'].mean()/eps, c(p['gauss'], p['box']), c(p['gauss'], p['sharp']), p['sharp'].min()))
fig, ax = plt.subplots(figsize=(5.2, 3.3))
for kind, c, ls, lab in (('gauss', 'k', '-', 'Gaussian'), ('box', 'r', '--', 'box'), ('sharp', 'b', '-.', 'sharp cutoff')): ax.semilogx(Ds, P[kind], color=c, ls=ls, label=lab)
ax.set_xlabel(r'nominal filter width $\Delta$ (m)'); ax.set_ylabel(r'SGS dissipation $\langle\Pi_\Delta\rangle/\varepsilon$'); ax.set_ylim(0.3, 1.0); ax.legend(loc='lower center')
fig.tight_layout(); save(fig, 'ch14_more4_filtshape', params=dict(N=N, nu=nu, t=2.0))
