import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
def blas(fpp0, eta_max=12, n=600):
    s = solve_ivp(lambda t, y: [y[1], y[2], -0.5*y[0]*y[2]], [0, eta_max], [0, 0, fpp0], t_eval=np.linspace(0, eta_max, n), rtol=1e-11, atol=1e-12)
    return s
fpp0 = brentq(lambda a: blas(a, 12, 20).y[1, -1]-1, 0.2, 0.5, xtol=1e-13)
s = blas(fpp0); eta, f, fp, fpp = s.t, *s.y
eta99 = np.interp(0.99, fp, eta); dstar = eta[-1]-f[-1]; th = quad(lambda e: np.interp(e, eta, fp)*(1-np.interp(e, eta, fp)), 0, 12, limit=200)[0]
print('Blasius', fpp0, eta99, dstar, th, dstar/th, 2*fpp0)
# plot Blasius
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3))
ax[0].plot(fp, eta, 'k-', label=r"$u/U=f'$"); ax[0].plot(fpp, eta, 'r--', label=r"$f''$ (shear stress)"); ax[0].plot(f, eta, 'b-.', label=r"$f$")
ax[0].axhline(eta99, color='g', ls=':'); ax[0].text(0.02, eta99+0.15, r'$\eta_{99}=%.2f$' % eta99, color='g')
ax[0].set_xlabel('$f,\\ f\',\\ f\'\'$'); ax[0].set_ylabel(r'$\eta=y\sqrt{U/\nu x}$'); ax[0].set_ylim(0, 8); ax[0].legend(loc='center right')
vv = 0.5*(eta*fp-f)
ax[1].plot(vv, eta, 'k-'); ax[1].set_xlabel(r'$v\sqrt{x/\nu U}=(\eta f^\prime-f)/2$'); ax[1].set_ylabel(r'$\eta$'); ax[1].set_ylim(0, 8)
ax[1].axvline(vv[-1], color='r', ls='--'); ax[1].text(vv[-1]-0.01, 1.0, r'$v_\infty=%.4f$' % vv[-1], color='r', rotation=90, ha='right')
fig.tight_layout(); fs.save(fig, 'ch26_blasius', params=dict(fpp0=fpp0, eta99=eta99, dstar=dstar, theta=th))
# Falkner-Skan
from scipy.integrate import solve_bvp
_T = np.linspace(0, 14, 800); _G = {}
def solve_fs(beta, guess_range=None):
    global _G
    if beta not in _G:
        # continuation from beta=0 in steps
        path = np.linspace(0, beta, max(2, int(abs(beta)*100)+2)) if beta != 0 else [0.0]
        y = np.array([_T-1+np.exp(-_T), 1-np.exp(-_T), np.exp(-_T)])
        for bt in path:
            sol = solve_bvp(lambda t, y, bt=bt: np.vstack([y[1], y[2], -y[0]*y[2]-bt*(1-y[1]**2)]), lambda ya, yb: [ya[0], ya[1], yb[1]-1], _T, y, tol=1e-9, max_nodes=100000)
            assert sol.success, bt
            y = sol.sol(_T)
        _G[beta] = y
    class S: pass
    r = S(); r.t = _T; r.y = _G[beta]
    return r.y[2, 0], r
betas = [-0.19, -0.1, 0.0, 0.5, 1.0, 2.0]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3)); rows = []
for i, b in enumerate(betas):
    lo = 1e-4 if b > -0.19 else 1e-6
    a, s = solve_fs(b)
    ax[0].plot(s.y[1], s.t, color=fs.C['krbcmg'[i]], ls=fs.LS[i], label=r'$\beta=%.4g$' % b)
    rows.append((b, a)); print('FS', b, a, 'delta*', s.t[-1]-s.y[0, -1])
ax[0].set_xlabel(r"$u/U_e=f'$"); ax[0].set_ylabel(r'$\eta$'); ax[0].set_ylim(0, 6); ax[0].legend(fontsize=8)
bb = np.linspace(-0.19, 2, 60); aa = []
for b in bb:
    try: aa.append(solve_fs(b)[0])
    except Exception: aa.append(np.nan)
ax[1].plot(bb, aa, 'k-'); ax[1].axhline(0, color='r', ls='--'); ax[1].set_xlabel(r'$\beta$'); ax[1].set_ylabel(r"$f''(0)$")
ax[1].plot([b for b, a in rows], [a for b, a in rows], 'bo', ms=4)
fig.tight_layout(); fs.save(fig, 'ch26_falknerskan', params=dict(rows=rows))
# thermal (flow solution extended linearly: f = eta - delta*, beyond eta=12)
etaT = np.concatenate([np.linspace(0, 12, 1200, endpoint=False), np.linspace(12, 600, 3000)]); fT = np.interp(etaT, eta, f); fT = np.where(etaT > 12, etaT-dstar, fT)
def tsolve(p):
    sol = solve_ivp(lambda t, y: [y[1], -0.5*p*np.interp(t, etaT, fT)*y[1]], [0, 600], [0, 1], t_eval=etaT, rtol=1e-9, atol=1e-13, method='LSODA')
    return 1-sol.y[0]/sol.y[0, -1], sol.y[1, 0]/sol.y[0, -1]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3)); Prs = [0.01, 0.7, 7, 100]; nus = []
for i, Pr in enumerate(Prs):
    th_, slope = tsolve(Pr); nus.append(slope); ax[0].plot(th_, etaT, color=fs.C['krbc'[i]], ls=fs.LS[i], label='Pr=%g' % Pr)
    print('thermal', Pr, slope, slope/Pr**(1/3), slope/Pr**0.5)
ax[0].plot(1-np.interp(etaT, eta, fp, right=1), etaT, 'g:', label='$1-u/U$'); ax[0].set_ylim(0, 40); ax[0].set_xlim(0, 1.02); ax[0].set_xlabel(r'$\theta=(T-T_\infty)/(T_w-T_\infty)$'); ax[0].set_ylabel(r'$\eta=y\sqrt{U/\nu x}$'); ax[0].legend(fontsize=8)
Pr = np.logspace(-2, 3, 21); sl = [tsolve(p)[1] for p in Pr]
ax[1].loglog(Pr, sl, 'ko', ms=3, label='numerical'); ax[1].loglog(Pr, 0.332*Pr**(1/3), 'r--', label=r'$0.332\,\mathrm{Pr}^{1/3}$'); ax[1].loglog(Pr, 0.564*Pr**0.5, 'b-.', label=r'$0.564\,\mathrm{Pr}^{1/2}$')
ax[1].set_xlabel('Pr'); ax[1].set_ylabel(r'$-\theta^\prime(0)$'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch26_thermal', params=dict(Pr=Prs, slope=nus))
# Thwaites cylinder
R = 1.0; x = np.linspace(1e-4, np.pi, 4000); U = 2*np.sin(x); dU = 2*np.cos(x)
I = np.concatenate([[0], np.cumsum(0.5*(U[1:]**5+U[:-1]**5)*np.diff(x))]); th2U6 = 0.45*I  # nu=1 units
lam = th2U6/U**6*dU
def ell(l): return np.where(l >= 0, 0.22+1.57*l-1.8*l**2, 0.22+1.402*l+0.018*l/(l+0.107))
def HH(l): return np.where(l >= 0, 2.61-3.75*l+5.24*l**2, 0.0731/(l+0.14)+2.088)
i = np.argmax(lam < -0.09); xs = np.interp(-0.09, lam[::-1][np.argmax(lam[::-1] < 0):][:1], x[:1]) if False else None
j = np.argmax(lam < -0.082); xsep = np.interp(-0.082, [lam[j], lam[j-1]], [x[j], x[j-1]]); print('Thwaites sep deg', np.degrees(xsep))
fig, ax = plt.subplots(figsize=(5.2, 3.3)); m = x < 2.05
ax.plot(np.degrees(x[m]), lam[m], 'k-', label=r'$\lambda(x)$'); ax.axhline(-0.082, color='r', ls='--', label=r'$\lambda=-0.082$')
ax.axvline(np.degrees(xsep), color='b', ls=':'); ax.text(np.degrees(xsep)-1, 0.03, r'$%.1f^\circ$' % np.degrees(xsep), color='b', ha='right')
ax.set_xlabel(r'angle from front stagnation point $x/R$ (degrees)'); ax.set_ylabel(r'$\lambda=\theta^2U^\prime/\nu$'); ax.legend(); ax.set_xlim(0, 118)
fs.save(fig, 'ch26_thwaites', params=dict(xsep_deg=np.degrees(xsep)))
