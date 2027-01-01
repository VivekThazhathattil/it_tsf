"""Integral thicknesses vs delta_99 from a noisy synthetic boundary-layer profile (Spalding + Coles wake, Re_tau=2000, 1% noise in U), Monte Carlo."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import brentq
kap, Bc, Pi, Re = 0.41, 5.0, 0.6, 2000.
def yp(U): ku = kap*U; return U + np.exp(-kap*Bc)*(np.exp(ku)-1-ku-ku**2/2-ku**3/6)
def Up(y, eta):
    e = np.minimum(eta, 1.0); U = np.array([brentq(lambda u: yp(u)-v, 0, 40) for v in np.minimum(y, Re)])
    return U + 2*Pi/kap*np.sin(np.pi*e/2)**2
def thick(y, U, Ue):
    f = U/Ue; y2 = np.r_[0, y]; f2 = np.r_[0, f]
    ds = np.trapezoid(1-f2, y2); th = np.trapezoid(f2*(1-f2), y2)
    fl = np.minimum.accumulate(f2[::-1])[::-1]  # no monotone fix, use first crossing
    i = np.argmax(f2 >= 0.99); d99 = y2[i-1] + (0.99-f2[i-1])*(y2[i]-y2[i-1])/(f2[i]-f2[i-1])
    return d99, ds, th
# truth: dense grid in y/delta where delta is the point at which the model reaches U_e (eta=1)
yfine = np.logspace(0, np.log10(1.4*Re), 4000); Uf = Up(yfine, yfine/Re)
Ue = Uf[-1]; t = thick(yfine, Uf, Ue); print('truth d99/delta=%.3f d*/delta=%.4f th/delta=%.4f H=%.3f Ue+=%.2f' % (t[0]/Re, t[1]/Re, t[2]/Re, t[1]/t[2], Ue))
Ud = Up(np.logspace(0, np.log10(1.4*Re), 90), np.logspace(0, np.log10(1.4*Re), 90)/Re); td = thick(np.logspace(0, np.log10(1.4*Re), 90), Ud, Ud[-1]); print('sampled noise-free (90 pts):', [round(a/b-1, 4) for a, b in zip(td, t)])
rng = np.random.default_rng(2); y = np.logspace(0, np.log10(1.4*Re), 90); Um = Up(y, y/Re)
R = []
for _ in range(1000):
    Un = Um*(1+0.01*rng.standard_normal(y.size)); Ue_est = Un[-5:].mean()
    # sublayer extrapolation: assume U+ = y+ below first point -> integrals start from the wall with linear U
    d, s, th = thick(y, Un, Ue_est); R.append((d, s, th))
R = np.array(R); tt = np.array(t); m = R.mean(0); sd = R.std(0)
for n, a, b, c in zip(['d99', 'd*', 'theta'], tt, m, sd): print('%s truth=%.1f mean=%.1f bias=%.1f%% sd=%.1f%%' % (n, a, b, 100*(b/a-1), 100*c/a))
H = R[:, 1]/R[:, 2]; print('H truth %.3f mean %.3f sd %.3f' % (tt[1]/tt[2], H.mean(), H.std()))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
ax[0].plot(Uf/Ue, yfine/Re, 'k', label='noise-free'); ax[0].plot((Um*(1+0.01*rng.standard_normal(y.size)))/Ue, y/Re, 'ro', ms=3, label='one noisy record')
ax[0].axvline(0.99, color='b', ls=':'); ax[0].set_ylim(0, 1.3); ax[0].set_xlim(0.6, 1.05); ax[0].set_xlabel(r'$U/U_e$'); ax[0].set_ylabel(r'$y/\delta$'); ax[0].legend(loc='upper left', fontsize=8)
for j, (n, c, ls) in enumerate(zip([r'$\delta_{99}$', r'$\delta^*$', r'$\theta$'], 'krb', fs.LS)):
    ax[1].hist(R[:, j]/tt[j], bins=40, histtype='step', color=c, ls=ls, label=n)
ax[1].set_xlabel('estimate / true value'); ax[1].set_ylabel('count'); ax[1].legend(loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch30_more4_thick', source_data=['synthetic Spalding+Coles, Monte Carlo seed 2'], params=dict(Re_tau=Re, Pi=Pi, noise=0.01))
