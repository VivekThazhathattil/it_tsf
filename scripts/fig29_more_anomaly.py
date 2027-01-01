"""Ch29 more: dissipation anomaly in decaying Burgers turbulence u_t+uu_x=nu u_xx, u0=sin x, via the exact Cole-Hopf solution; eps(t)=nu<u_x^2> for several nu vs the inviscid shock limit (du)^3/(24 pi)."""
from figstyle import *
from scipy.special import ive
from scipy.optimize import brentq
def eps_t(nu, ts):
    x = np.unique(np.concatenate([np.linspace(0, 2*np.pi, 1200), np.pi+np.linspace(-0.03, 0.03, 2400)])); out = []
    for t in ts:
        y = np.linspace(-3*np.pi, 5*np.pi, 12001); dy = y[1]-y[0]; d = x[:, None]-y[None, :]
        lw = -d**2/(4*nu*t)+np.cos(y)[None, :]/(2*nu); lw -= lw.max(1, keepdims=True); w = np.exp(lw); w /= w.sum(1, keepdims=True)
        m = (w*d).sum(1); var = (w*d**2).sum(1)-m**2; ux = 1/t-var/(2*nu*t**2); out.append(nu*np.trapezoid(ux**2, x)/(2*np.pi))
    return np.array(out)
ts = np.linspace(0.1, 3, 20); fig, ax = plt.subplots(figsize=(4.8, 3.2))
for nu, ls, c in [(1e-1, '-', 'k'), (1e-2, '--', 'r'), (1e-3, '-.', 'b')]:
    ax.plot(ts, eps_t(nu, ts), ls, color=c, label=fr'$\nu={nu:g}$')
tt = np.linspace(1.0001, 3, 200); x0 = np.array([brentq(lambda s: s+t*np.sin(s)-np.pi, 0, np.arccos(-1/t)) for t in tt]); du = 2*np.sin(x0)
ax.plot(tt, du**3/(24*np.pi), 'g:', lw=1.6, label=r'inviscid limit $(\Delta u)^3/(24\pi)$')
ax.set_xlabel(r'time $t$'); ax.set_ylabel(r'dissipation rate $\varepsilon=\nu\langle u_x^2\rangle$'); ax.legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch29_more_anomaly', params=dict(nus=[0.1, 0.01, 0.001]))
print(eps_t(1e-3, [1.5, 3.0]), eps_t(1e-2, [1.5, 3.0]), (2*np.sin(brentq(lambda s: s+1.5*np.sin(s)-np.pi, 0, np.arccos(-1/1.5))))**3/(24*np.pi))
