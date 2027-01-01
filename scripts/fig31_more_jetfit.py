"""ch31 more: (4) virtual origin and decay constant of a round jet from centreline data (synthetic data, linear fit of 1/U_c)."""
from figstyle import *
rng = np.random.default_rng(9)
D = 0.010; Uj = 30.0; Bt = 6.0; x0t = 3.0*D
x = np.linspace(12*D, 50*D, 14); Uc = Uj*Bt*D/(x-x0t)*(1+0.03*rng.standard_normal(x.size))
A = np.vstack([x, np.ones_like(x)]).T; w = Uc**2  # weights: relative error 3% on Uc gives error in 1/Uc proportional to 1/Uc
sl, ic = np.linalg.lstsq(A*np.sqrt(w)[:, None], (1/Uc)*np.sqrt(w), rcond=None)[0]
Bf = 1/(sl*Uj*D); x0f = -ic/sl; print('fit B', Bf, 'x0/D', x0f/D)
# covariance of the fit
r = (1/Uc-(sl*x+ic)); s2 = np.sum(w*r**2)/(x.size-2); cov = s2*np.linalg.inv((A*np.sqrt(w)[:, None]).T@(A*np.sqrt(w)[:, None])); print('se slope %', 100*np.sqrt(cov[0, 0])/sl, 'se x0/D', np.sqrt((np.sqrt(cov[1, 1])/sl)**2+(ic*np.sqrt(cov[0, 0])/sl**2)**2)/D)
# naive: assume x0=0, fit B from U_c = B Uj D / x at each point
Bnaive = Uc*x/(Uj*D); print('naive B at first and last point', Bnaive[0], Bnaive[-1])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].plot(x/D, Uj/Uc, 'ko', ms=3, label='synthetic data'); xx = np.linspace(0, 52, 10)*D; ax[0].plot(xx/D, (sl*xx+ic)*Uj, 'r--', label=r'linear fit: $B=%.2f$, $x_0/D=%.1f$' % (Bf, x0f/D))
ax[0].plot(xx/D, (xx-x0t)/(Bt*D), 'b:', lw=1.0, label='truth'); ax[0].set_xlim(0, 52); ax[0].set_ylim(0, 8.5); ax[0].set_xlabel(r'$x/D$'); ax[0].set_ylabel(r'$U_j/U_c$'); ax[0].legend(fontsize=8, loc='upper left')
ax[1].plot(x/D, Bnaive, 'k-o', ms=3, label=r'$B_{\rm app}=U_cx/(U_jD)$ (assumes $x_0=0$)'); ax[1].axhline(Bt, color='r', ls='--', label='true $B$')
ax[1].set_xlabel(r'$x/D$'); ax[1].set_ylabel(r'apparent $B$'); ax[1].set_ylim(3, 8); ax[1].legend(fontsize=8, loc='lower right')
fig.tight_layout(); save(fig, 'ch31_more_jetfit', params=dict(B=Bt, x0_over_D=3.0, noise=0.03, seed=9))
Bs, xs = [], []
for _ in range(2000):
    U_ = Uj*Bt*D/(x-x0t)*(1+0.03*rng.standard_normal(x.size)); wv = U_**2
    s_, i_ = np.linalg.lstsq(A*np.sqrt(wv)[:, None], (1/U_)*np.sqrt(wv), rcond=None)[0]; Bs.append(1/(s_*Uj*D)); xs.append(-i_/s_/D)
print('Monte Carlo B mean/std', np.mean(Bs), np.std(Bs), 'x0/D mean/std', np.mean(xs), np.std(xs), 'corr', np.corrcoef(Bs, xs)[0, 1])
